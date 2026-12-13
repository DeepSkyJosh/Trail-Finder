# Trail Finder 0.2 • Local preview

Review an astrophotography session for possible moving-object trails. All scanning runs in the browser on your computer.

## Start here

1. Extract the ZIP. Open Trail-Finder.html in desktop Chrome or Edge. The HTML file contains the complete application.
2. Choose **Scan simulated frames**. The second of three generated FITS images contains a diagonal trail.
3. Choose **Open folder** for a session of lights, or **Select files** for individual exposures. Your browser may call this uploading. The app reads files locally.
4. Filter by **With trails** and inspect each result. Toggle the overlay to compare the original preview. Use **Dismiss** for false positives or **Mark trail** and click both ends to add a missed line.
5. Choose **Export JSON** before closing or switching sessions. Export records include filenames, capture times, review status, endpoints in one-based FITS coordinates and available sky coordinates. The app cannot reload exports yet.

## Data and privacy

The app has no account, telemetry, server or automatic network requests. It reads each file without altering the original. Project Pluto is optional and needs internet access. Opening that link sends the displayed observer latitude and longitude, approximate exposure midpoint and sky position to the external site. Check the observer values before opening the link. Initial values use FITS site coordinates rounded to a tenth of a degree when present.

## Scope

- Uncompressed two-dimensional primary FITS images up to 256 MiB per file, with BITPIX 8, 16, 32 or -32 and headers up to 256 KiB. Select light frames only.
- The preview downsamples and stretches intensity. Bright stars and nebulosity can trigger false positives. Short, faint or curved trails may be missed. The scanner returns up to four line suggestions per frame.
- Sky coordinates require an existing TAN or TAN-SIP solution with a CD matrix. The lookup assumes DATE-OBS is the UTC exposure start and EXPTIME is in seconds. It checks one position and time. A nearby satellite is only a lead.
- Automatic satellite and aircraft identification, blind plate solving and cross-frame event grouping are future work.
