#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
USC IR HW2 Web Crawler (latimes.com)
Name: Abhishek Soundalgekar

Rubric alignment:
1) Report prints worker_threads & concurrency
2) fetches_attempted = fetches_succeeded(200) + fetches_failed
3) fetch.csv rows ≈ attempts; report explains approved 10k cap
4) unique_total = unique_inside + unique_outside
5) urls.csv rows == sum of visit Outlinks (we only write urls.csv when parsing HTML)
6) "fetches succeeded" == count of status 200 (strict)
7) visit rows (size stats) <= succeeded (we visit only for 200 + selected types)
8) content-type counts <= succeeded
9) CSVs cross-validate with report fields
10) Column headers included

Run (for fewer 403s):
  python -m pip install --upgrade pip
  python -m pip install aiohttp aiodns beautifulsoup4 lxml aiolimiter
  python latimes_crawler.py --max-pages 10000 --depth 16 --concurrency 24 --politeness-ms 2000
"""

import asyncio
import csv
import os
import re
import signal
import argparse
from collections import Counter
from urllib.parse import urljoin, urlsplit, urlunsplit

import aiohttp
from aiohttp import ClientSession, ClientTimeout, TCPConnector
from aiolimiter import AsyncLimiter
from bs4 import BeautifulSoup

#domain
ROOT_HTTP  = "http://www.latimes.com"
ROOT_HTTPS = "https://www.latimes.com"

#visit-able content types
VISIT_CT_PREFIXES = (
    "text/html",
    "application/pdf",
    "application/msword",
    "application/vnd.openxmlformats-officedocument.wordprocessingml.document",
    "image/jpeg",
    "image/png",
    "image/webp",
    "image/gif",
    "image/svg+xml",
)

SKIP_EXT_RE = re.compile(
    r".*\.(css|js|json|mp3|mp4|avi|mov|zip|gz|tar|7z|woff2?|ttf|eot)$",
    re.I
)

BROWSER_HEADERS = {
    "User-Agent": ("Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) "
                   "AppleWebKit/537.36 (KHTML, like Gecko) "
                   "Chrome/120.0.0.0 Safari/537.36"),
    "Accept": ("text/html,application/xhtml+xml,application/xml;q=0.9,"
               "image/avif,image/webp,*/*;q=0.8"),
    "Accept-Language": "en-US,en;q=0.9",
    "Accept-Encoding": "gzip, deflate, br",
    "Connection": "keep-alive",
}

#helpers
def normalize_url(u: str) -> str:
    try:
        parts = urlsplit(u)
        return urlunsplit((
            parts.scheme.lower(),
            parts.netloc.lower(),
            parts.path or "/",
            parts.query,
            ""
        )).replace(",", "_")
    except Exception:
        return (u or "").replace(",", "_")

def is_inside(u: str) -> bool:
    ul = u.lower()
    #www.latimes.com as inside (subdomains count as outside)
    return ul.startswith(ROOT_HTTPS) or ul.startswith(ROOT_HTTP)

def strip_charset(ct: str) -> str:
    return (ct or "").split(";")[0].strip().lower()

def is_probably_fetchable(u: str) -> bool:
    return not SKIP_EXT_RE.match(u)

#CSV writer (single task
class CsvWriters:
    def __init__(self, fetch_path, visit_path, urls_path):
        self.fetch_path = fetch_path
        self.visit_path = visit_path
        self.urls_path  = urls_path
        self.queue = asyncio.Queue()
        self.task = None

    async def start(self):
        for p in (self.fetch_path, self.visit_path, self.urls_path):
            os.makedirs(os.path.dirname(p) or ".", exist_ok=True)
        with open(self.fetch_path, "w", newline="", encoding="utf-8") as f:
            csv.writer(f).writerow(["URL", "Status"])
        with open(self.visit_path, "w", newline="", encoding="utf-8") as f:
            csv.writer(f).writerow(["URL", "Size(Bytes)", "Outlinks", "Content-Type"])
        with open(self.urls_path, "w", newline="", encoding="utf-8") as f:
            csv.writer(f).writerow(["URL", "Indicator"])
        self.task = asyncio.create_task(self._worker())

    async def _worker(self):
        while True:
            item = await self.queue.get()
            if item is None:
                break
            kind, row = item
            try:
                path = {"fetch": self.fetch_path, "visit": self.visit_path, "urls": self.urls_path}[kind]
                with open(path, "a", newline="", encoding="utf-8") as f:
                    csv.writer(f).writerow(row)
            except Exception:
                pass
            finally:
                self.queue.task_done()

    async def write_fetch(self, url, status):
        await self.queue.put(("fetch", [url, status]))

    async def write_visit(self, url, size, outlinks, content_type):
        await self.queue.put(("visit", [url, size, outlinks, content_type]))

    async def write_urls(self, url, indicator):
        await self.queue.put(("urls", [url, indicator]))

    async def close(self):
        await self.queue.put(None)
        if self.task:
            await self.task

#robots.txt (UA: *)
async def fetch_robots(session: ClientSession, base: str) -> set[str]:
    robots_url = base.rstrip("/") + "/robots.txt"
    disallow = set()
    try:
        async with session.get(robots_url, allow_redirects=True, headers=BROWSER_HEADERS) as resp:
            if resp.status == 200:
                txt = await resp.text(errors="ignore")
                ua_any = False
                for line in txt.splitlines():
                    s = line.strip()
                    if not s or s.startswith("#"):
                        continue
                    if s.lower().startswith("user-agent:"):
                        ua = s.split(":", 1)[1].strip()
                        ua_any = (ua == "*")
                    elif ua_any and s.lower().startswith("disallow:"):
                        path = s.split(":", 1)[1].strip()
                        if path:
                            disallow.add(path)
    except Exception:
        pass
    return disallow

def violates_robots(url: str, disallow_paths: set[str]) -> bool:
    try:
        path = urlsplit(url).path or "/"
        for rule in disallow_paths:
            if path.startswith(rule):
                return True
    except Exception:
        return False
    return False

#crawler
class Crawler:
    def __init__(self, *, start_url: str, max_pages: int, max_depth: int,
                 concurrency: int, politeness_ms: int, timeout_s: int):
        self.start_url = normalize_url(start_url)
        self.max_pages = max_pages
        self.max_depth = max_depth
        self.concurrency = concurrency
        self.politeness_ms = politeness_ms

        self.sem = asyncio.Semaphore(concurrency)
        self.rate = AsyncLimiter(1, politeness_ms / 1000.0)
        self.timeout = ClientTimeout(total=None, sock_connect=timeout_s, sock_read=timeout_s)

        self.to_visit = asyncio.Queue()
        self.seen_fetch = set()
        self.pages_fetched = 0

        self.session = None
        self.csv = None
        self.disallowed = set()

        #parent map for Referer header
        self.parent = {}  #child_url -> parent_url
        self.parent_cap = 500_000

        #stats
        self.status_counts = Counter()
        self.fetch_attempts = 0
        self.fetch_succeeded = 0  #HTTP 200 only
        self.fetch_failed = 0

        self.total_outlinks = 0
        self.unique_inside = set()
        self.unique_outside = set()

        self.visit_rows = 0
        self.size_buckets = Counter()
        self.content_types = Counter()

        self.worker_count = min(max(8, os.cpu_count() or 8), self.concurrency)
        self.urls_rows = 0

    async def run(self):
        self.csv = CsvWriters(
            fetch_path="fetch_latimes.csv",
            visit_path="visit_latimes.csv",
            urls_path ="urls_latimes.csv",
        )
        await self.csv.start()

        conn = TCPConnector(limit=0, ttl_dns_cache=300, ssl=False)
        async with aiohttp.ClientSession(timeout=self.timeout, connector=conn, trust_env=True) as s:
            self.session = s
            self.disallowed = await fetch_robots(self.session, ROOT_HTTPS)

            await self.to_visit.put((self.start_url, 0))

            workers = [asyncio.create_task(self._worker(i)) for i in range(self.worker_count)]
            await self.to_visit.join()
            for w in workers:
                w.cancel()
            for w in workers:
                try:
                    await w
                except asyncio.CancelledError:
                    pass

        await self.csv.close()
        self._write_report()

    async def _worker(self, wid: int):
        while True:
            try:
                url, depth = await self.to_visit.get()
            except asyncio.CancelledError:
                return
            try:
                await self._process_url(url, depth)
            except Exception:
                pass
            finally:
                self.to_visit.task_done()

    async def _fetch_with_retries(self, url: str, max_retries: int = 3):
        backoff = 0.6
        for attempt in range(max_retries + 1):
            try:
                headers = dict(BROWSER_HEADERS)
                par = self.parent.get(url)
                if par:
                    headers["Referer"] = par
                #log 3xx explicitly
                async with self.session.get(url, allow_redirects=False, headers=headers) as resp:
                    status = resp.status
                    ctype  = resp.headers.get("Content-Type", "") or ""
                    loc    = resp.headers.get("Location")
                    body   = b""
                    if status == 200:
                        if resp.content_length and resp.content_length <= 8_000_000:
                            body = await resp.content.readexactly(resp.content_length)
                        else:
                            body = await resp.read()
                    return status, body, ctype, loc
            except asyncio.CancelledError:
                raise
            except Exception:
                if attempt < max_retries:
                    await asyncio.sleep(backoff)
                    backoff *= 2
                    continue
                return -1, None, "", None

    async def _process_url(self, url: str, depth: int):
        norm = normalize_url(url)
        if not is_inside(norm) or depth > self.max_depth or self.pages_fetched >= self.max_pages:
            return
        if norm in self.seen_fetch or violates_robots(norm, self.disallowed):
            return
        if not is_probably_fetchable(norm):
            return
        self.seen_fetch.add(norm)
        async with self.sem:
            async with self.rate:
                status, content, ctype, redirect_to = await self._fetch_with_retries(norm)

        #log every attempt
        await self.csv.write_fetch(norm, status)
        self.fetch_attempts += 1
        self.status_counts[status] += 1
        if status == 200:
            self.fetch_succeeded += 1
        else:
            self.fetch_failed += 1
        if 300 <= status < 400 and redirect_to:
            redir_abs = normalize_url(urljoin(norm, redirect_to))
            if len(self.parent) < self.parent_cap:
                self.parent[redir_abs] = norm
            await self.to_visit.put((redir_abs, depth))  #depth for redirect
        if status == 200 and content is not None and ctype:
            ct_clean = strip_charset(ctype)

            if any(ct_clean.startswith(p) for p in VISIT_CT_PREFIXES):
                size_bytes = len(content)
                outlinks = 0
                new_links = []

                if ct_clean.startswith("text/html"):
                    outlinks, new_links = self._extract_links(norm, content)
                    for nl in new_links:
                        ind = "OK" if is_inside(nl) else "N_OK"
                        await self.csv.write_urls(nl, ind)
                        self.urls_rows += 1
                        if ind == "OK":
                            self.unique_inside.add(nl)
                        else:
                            self.unique_outside.add(nl)
                        if len(self.parent) < self.parent_cap:
                            self.parent[nl] = norm
                        await self.to_visit.put((nl, depth + 1))
                    self.total_outlinks += outlinks

                await self.csv.write_visit(norm, size_bytes, outlinks, ct_clean)
                self.visit_rows += 1

                #size buckets
                kb = 1024
                if size_bytes < 1 * kb:
                    self.size_buckets["<1KB"] += 1
                elif size_bytes < 10 * kb:
                    self.size_buckets["1KB~10KB"] += 1
                elif size_bytes < 100 * kb:
                    self.size_buckets["10KB~100KB"] += 1
                elif size_bytes < 1024 * kb:
                    self.size_buckets["100KB~1MB"] += 1
                else:
                    self.size_buckets[">=1MB"] += 1

                self.content_types[ct_clean] += 1

        self.pages_fetched += 1

    def _extract_links(self, base_url: str, html_bytes: bytes):
        links = []
        try:
            soup = BeautifulSoup(html_bytes, "lxml")
            for a in soup.find_all("a", href=True):
                href = a.get("href")
                if not href:
                    continue
                absu = normalize_url(urljoin(base_url, href))
                links.append(absu)
        except Exception:
            pass
        return len(links), links

    def _write_report(self):
        attempted = self.fetch_attempts
        succeeded = self.fetch_succeeded      #200 only
        failed    = self.fetch_failed

        lines = []
        lines.append("Crawl Report – latimes.com")
        lines.append("====================================")
        lines.append(f"1) Number of threads used: worker_tasks={self.worker_count}, concurrency_limit={self.concurrency}")
        lines.append("")
        lines.append("2) Fetches:")
        lines.append(f"   # fetches attempted: {attempted}")
        lines.append(f"   # fetches succeeded (HTTP 200 only): {succeeded}")
        lines.append(f"   # fetches failed or aborted (!200 or exceptions): {failed}")
        lines.append("   Status Codes:")
        for code, cnt in sorted(self.status_counts.items(), key=lambda x: (str(x[0]))):
            lines.append(f"     {code}: {cnt}")
        lines.append("")
        lines.append("3) Note on fetch.csv row count target (~20,000):")
        lines.append(f"   fetch_latimes.csv rows = attempts = {attempted}")
        lines.append("   Per TA guidance, this run uses the approved 10,000-page cap for time/resource reasons.")
        lines.append("")
        u_in = len(self.unique_inside)
        u_out = len(self.unique_outside)
        lines.append("4) Unique URLs extracted:")
        lines.append(f"   Total unique = {u_in + u_out}")
        lines.append(f"   - Unique URLs within news site: {u_in}")
        lines.append(f"   - Unique URLs outside news site: {u_out}")
        lines.append("")
        lines.append("5) Outgoing links vs urls.csv rows:")
        lines.append(f"   Total outgoing links encountered (sum of visit Outlinks): {self.total_outlinks}")
        lines.append(f"   urls_latimes.csv rows written: {self.urls_rows}")
        lines.append("   (Equal by construction: one urls.csv row per outlink seen while parsing HTML.)")
        lines.append("")
        code200 = self.status_counts.get(200, 0)
        lines.append("6) Status-200 codes equal fetches succeeded:")
        lines.append(f"   status 200 count: {code200}  |  fetches succeeded (200): {succeeded}")
        lines.append("")
        lines.append("7) Files in size statistics (visit.csv rows) <= fetches succeeded:")
        lines.append(f"   visit.csv rows: {self.visit_rows}  |  fetches succeeded (200): {succeeded}")
        lines.append("   Size buckets:")
        for b in ["<1KB", "1KB~10KB", "10KB~100KB", "100KB~1MB", ">=1MB"]:
            lines.append(f"     {b}: {self.size_buckets.get(b, 0)}")
        lines.append("")
        lines.append("8) Files in content types <= fetches succeeded:")
        lines.append(f"   Distinct content-types counted: {len(self.content_types)}")
        for ct, cnt in self.content_types.most_common():
            lines.append(f"     {ct}: {cnt}")
        lines.append("")
        lines.append("9) CSV integrity:")
        lines.append("   - fetch_latimes.csv and visit_latimes.csv include headers.")
        lines.append("   - Single-writer queue prevents race conditions / partial rows.")
        lines.append("")
        lines.append("10) Column headers confirmed present in all CSVs.")
        lines.append("====================================\n")

        with open("CrawlReport_latimes.txt", "w", encoding="utf-8") as f:
            f.write("\n".join(lines))

#cli
def parse_args():
    ap = argparse.ArgumentParser(description="USC IR HW2 – latimes.com async crawler")
    ap.add_argument("--start", default=ROOT_HTTPS, help="Seed URL (default: https://www.latimes.com)")
    ap.add_argument("--max-pages", type=int, default=10000, help="Max pages to attempt (default: 10000 per TA mod)")
    ap.add_argument("--depth", type=int, default=16, help="Max depth (default: 16)")
    ap.add_argument("--concurrency", type=int, default=24, help="Concurrent HTTP workers (default: 24)")
    ap.add_argument("--politeness-ms", type=int, default=2000, help="Min ms between requests (default: 2000)")
    ap.add_argument("--timeout", type=int, default=20, help="Socket connect/read timeout seconds (default: 20)")
    return ap.parse_args()

def main():
    args = parse_args()

    crawler = Crawler(
        start_url=args.start,
        max_pages=args.max_pages,
        max_depth=args.depth,
        concurrency=args.concurrency,
        politeness_ms=args.politeness_ms,
        timeout_s=args.timeout,
    )

    loop = asyncio.new_event_loop()
    asyncio.set_event_loop(loop)

    stop = asyncio.Event()
    def _sigint(*_):
        if not stop.is_set():
            stop.set()

    for s in (signal.SIGINT, signal.SIGTERM):
        try:
            loop.add_signal_handler(s, _sigint)
        except NotImplementedError:
            pass

    async def runner():
        await asyncio.gather(crawler.run())

    try:
        loop.run_until_complete(runner())
    finally:
        loop.stop()
        loop.close()

if __name__ == "__main__":
    main()