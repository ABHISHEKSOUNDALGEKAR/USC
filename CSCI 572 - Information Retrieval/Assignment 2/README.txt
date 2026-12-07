README — HW2 Web Crawler (LATimes)
NAME: Abhishek Soundalgekar
USC ID: 2089011000
Course: USC CSCI 572 — Information Retrieval

This folder contains my web crawler for https://www.latimes.com and the
resulting CSVs/report required by the assignment. I implemented the crawler
in Python using asyncio + aiohttp to get high-throughput, polite I/O without
needing multiple Java-style classes. This README explains what I built,
how to run it, exactly how the metrics are computed (to map to the rubric),
and my observed results for the 10k-run allowance.

Files included (as submitted):
- latimes_crawler.py           (source code — single-file implementation)
- fetch_latimes.csv            (every fetch attempt, incl. 3xx/4xx/5xx)
- visit_latimes.csv            (only successful 200 responses of selected types)
- CrawlReport_latimes.txt      (my generated crawl report)

Note: I intentionally did NOT include urls_latimes.csv in the submission,
per the TA instructions (“do not include urls_* in your zip”).


How to run-

1) Install deps:
   pip install --upgrade pip
   pip install aiohttp aiodns beautifulsoup4 lxml aiolimiter

2) Run a rubric-ready crawl (10k attempts per TA mod):
   python latimes_crawler.py --max-pages 10000 --depth 16 --concurrency 24 --politeness-ms 2000

   - This run is polite: 1 request per 2000 ms enforced via AsyncLimiter.
   - I used browser-like headers and a Referer map (child -> parent) to reduce 403s.
   - I do NOT auto-follow redirects; each 3xx is logged and the Location target is enqueued as a separate URL.

3) Outputs:
   - fetch_latimes.csv
   - visit_latimes.csv
   - urls_latimes.csv (generated but not submitted)
   - CrawlReport_latimes.txt


• Single Python file: I kept things simple (controller + crawler in one) since we aren’t tied to crawler4j’s class structure.
• Async concurrency: I/O-bound crawling gets the biggest win from asyncio/aiohttp instead of CPU threads.
  The code uses an asyncio.Semaphore for concurrent workers and aiolimiter for politeness.
• Browser-like headers: A realistic User-Agent, Accept, and Accept-Encoding reduce bot blocks and improve the 200 rate.
• Referer map: When I enqueue outlinks, I remember parent → child and send the parent URL as the Referer for the child.
  This is a common signal real browsers send and reduces “suspicious” fetches.
• Redirect handling: I don’t auto-follow redirects. I log 3xx in fetch.csv and enqueue the Location as a new URL.
  This makes fetch.csv more informative, and it also ensures “fetches attempted” can be greater than visit rows.
• “Inside” rule: Inside means URLs that start with http(s)://www.latimes.com. Subdomains are treated as outside, by design.
• urls_latimes.csv policy (rubric #5): I only write to urls_latimes.csv while parsing HTML outlinks from pages I visited
  (status 200 + allowed content type). Because I write exactly once per discovered outlink, the total rows in urls_*
  equals the sum of Outlinks across visit_* (this is how I guarantee #5).
• Content types for visit: I only write visit rows for successful HTTP 200 responses whose Content-Type starts with:
  - text/html
  - application/pdf
  - application/msword
  - application/vnd.openxmlformats-officedocument.wordprocessingml.document
  - and a few common images (jpeg/png/webp/gif/svg) — though LATimes anchors are overwhelmingly HTML.
• Success definition (rubric #6): I count “fetches succeeded” as HTTP 200 only. All non-200 codes (including other 2xx)
  are grouped as “failed or aborted” for rubric alignment. The report prints this clearly.

My LATimes results (10k run — TA-approved cap)
From my run with:
  --max-pages 10000
  --concurrency 24
  --politeness-ms 2000

1) Number of threads used:
   worker_tasks=8, concurrency_limit=24

2) Fetches:
   # fetches attempted: 10007
   # fetches succeeded (HTTP 200 only): 9926
   # fetches failed or aborted (!200 or exceptions): 81

   Status Codes:
     200: 9926
     301: 38
     302: 31
     404: 12

3) “Close to 20k” note:
   I used the approved 10,000-page cap (TA mod). The report states this explicitly.

4) Unique URLs extracted:
   Total unique = 141,225
     - Unique within news site: 40,592
     - Unique outside news site: 100,633

5) Outgoing links vs urls.csv rows:
   Total outgoing links encountered (sum of visit Outlinks): 2,554,400
   urls_latimes.csv rows written: 2,554,400
   (Equal by construction—one urls.csv row per HTML outlink parsed.)

6) “200 equals succeeded”:
   status 200 count: 9,926  |  fetches succeeded (200): 9,926

7) Size stats vs succeeded:
   visit.csv rows: 9,926  |  fetches succeeded (200): 9,926
   Size buckets:
     <1KB: 1
     1KB~10KB: 3
     10KB~100KB: 223
     100KB~1MB: 9,629
     >=1MB: 70

8) Content types vs succeeded:
   Distinct content-types counted: 1
     text/html: 9,926
   (LATimes anchors are overwhelmingly HTML; images tend to be in <img src>, which my crawler doesn’t follow
    as an “outlink” unless they appear in anchors.)

9) CSV integrity:
   - fetch_latimes.csv and visit_latimes.csv include headers.
   - Single writer task (queue) avoids race conditions.
   - The numbers in CSVs match those printed in the report.

10) Headers:
   Confirmed present in all CSVs.

Submission checklist I followed
-Included source code used (latimes_crawler.py).
-Included fetch_latimes.csv, visit_latimes.csv, CrawlReport_latimes.txt.
-Did NOT include urls_latimes.csv (per TA note).
-Report text clearly states success definition (200 only), inside-domain rule, and redirect policy.
-“10k cap” note present (rubric #3).
-All CSVs have headers.
That’s it. Thanks for reading!