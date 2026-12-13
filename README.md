# Trail Finder 0.6 • Mac preview

Scan a night of FITS images locally and review possible satellite and aircraft trails.

## First run

1. Extract the ZIP and double-click **Start Trail Finder.command**. Keep Terminal open while you use the browser window. Close the helper with Control-C in Terminal. Requires Ruby, WEBrick and curl on macOS.
2. Leave aircraft replay off unless you want the extra downloads described below.
3. Click **Choose folder & analyze** and select your light frames. Your browser may call folder selection an upload. The browser reads the images locally. Check the FITS latitude, longitude and elevation. West and south are negative. Click **Confirm site & match**. A correction applies to the whole folder, so separate sessions from different sites. Optional **Remember this site locally** saves one location. Headers must agree exactly for automatic reuse. Use **Forget site** to delete it.
4. Watch the identification status as results arrive. The filter opens Candidates when possible, then With trails or All frames. Choosing a filter or frame overrides automatic switching. Click a frame, then a trail for the candidate name, identifier and supporting measurements. Check the overlay. Use **Dismiss** to remove false positives or **Mark trail** and click two endpoints to add one.
5. Export JSON when scanning and lookups have finished. Save before changing sessions or closing the window. Exports include filenames, times, pixel and sky coordinates, candidate information and any lookup errors. Reopening exports is unsupported.

**Try sample** scans three simulated frames. Frame two contains the test line. The simulation has no real sky position.

## Slow satellite passes

After the scan finishes, look under Identification for a ▶ button with a satellite name and UTC time. Select it to play the pass in capture order, including across exposure changes. A green ring marks the measured peak and a pink cross marks the prediction. Pause in Trail Review or select another frame. Playback uses a constant delay, not real time.

This experimental search uses the confirmed site and local catalog to check objects with orbital periods near one day. It looks for changing pixels in registered images with a sky solution, including inferred solutions. At least five consistent detections spanning 20 preview pixels are required. Offsets and scatter are measured in preview pixels. Scatter describes consistency after accounting for a common displacement. A nearby star, poor registration or inaccurate orbit can still produce a misleading match. The ordinary long-streak search runs separately.

## Privacy and downloads


- Images stay on the computer. The Mac launcher serves the app only on the loopback interface. The helper requests a historical [CelesTrak catalog mirror](https://github.com/caelo-works/tle-mirror) from GitHub by UTC day, verifies its SHA-256 manifest and caches it in ~/Library/Caches/TrailFinder. The optional saved site is stored there as observatory.json, or in browser storage in standalone mode. Project Pluto only receives the rounded site (0.1°), time and sky position if you open the reference link. No result from it changes the score. Open **Trail-Finder.html** directly for offline use. Confirm the site and choose **Load TLE catalog** with a plain text two-line or three-line catalog near the observation date. This also works if the archive lacks coverage or GitHub rate limits requests. The embedded satellite.js 6.0.1 library includes its MIT notice.
- Aircraft matching is experimental. It downloads worldwide ADS-B replay data from GitHub by UTC date and half-hour interval. The date is sent to the archive. Site filtering happens locally. Finding one interval can require up to 1 GB of range downloads, with additional disk space for extracted data. Adjacent intervals may be needed. Files persist under ~/Library/Caches/TrailFinder and may be removed after quitting. Use an unmetered connection. Recent or incomplete days may be unavailable.
- Aircraft data courtesy of [ADSB.lol](https://www.adsb.lol/docs/open-data/historical), [Open Database License 1.0](https://opendatacommons.org/licenses/odbl/1-0/). The aircraft link opens a tracker for that aircraft. Recorded callsigns can vary over the course of a day.

## Interpreting results

Use uncompressed two-dimensional primary FITS images, BITPIX 8, 16, 32 or -32, up to 256 MiB and headers up to 256 KiB. The app assumes DATE-OBS is UTC exposure start and EXPTIME is seconds. A TAN or TAN-SIP solution with a CD matrix is needed for identification. When possible, the scanner estimates missing coordinates by matching stars to a nearby solved exposure of the same target, dimensions and exposure length. This assumes a translation and similar camera orientation. Isolated unsolved frames need external plate solving.

When frames align, the scanner checks for a brighter center than the sides along at least 65% of sampled positions after differencing. This experimental filter can miss faint or intermittent trails. Up to four line suggestions are retained per frame. Faint, short, curved or repeated trails can be missed. Satellite candidates use approximate straight-line motion, endpoint separation and angular agreement. The local SGP4 model uses the nearest available orbital epoch for each NORAD number within seven days. Pink dashes approximate the top predicted path near the trail. The app shows up to three candidates and flags repeats in neighboring frames. Path fit starts at 99 and subtracts 9 points per arcminute of maximum cross-track error, 3 per degree of angle difference, 5 per arcminute of endpoint gap and 2 per day of absolute epoch difference, rounded and floored at zero. This heuristic is not a probability. A repeated ID is supporting context only. Catalog coverage, particularly for new objects, is incomplete. A missing candidate does not rule out a satellite. Aircraft estimates use interpolated replay positions and approximate altitude. Check the evidence before attributing a trail. Missing coverage, a clock error, atmospheric effects or a plate solution error can change the result.
