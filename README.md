# Chronos Survey 1.0

**Search archival sky images for moving objects without keeping an AI assistant running.** Chronos uses local Python and C++ programs to find, download and analyze observations. A search consumes no AI tokens and needs no AI account or API key. If you use AI to review candidates, you can save your quota for the most promising tracks.

[Download version 1.0](https://github.com/AstrozetaPro/chronos-survey/releases/download/v1.0/chronos-survey-v1.0-updated-guide.zip) · [Quick start](#quick-start-on-macos) · [Release notes](https://github.com/AstrozetaPro/chronos-survey/releases/tag/v1.0) · [MIT license](LICENSE)

## Why use Chronos?

| Advantage | What it means for a search |
| --- | --- |
| **Unattended runs with no AI usage** | Start a run and close the browser tab. The local worker handles routine decisions, retries failed transfers and saves progress. You can return to review candidates and any jobs that need approval. |
| **Scientific value guides the queue** | Chronos weighs image depth, exposure count, time span and repeat visits. Even a single image can earn priority if it could extend a candidate track. [See the ranking rules](#how-chronos-ranks-survey-data). |
| **Automatic planning and downloads** | Chronos selects fields, queries public archives, groups exposures and retrieves eligible images. You do not have to collect download links or schedule each observation. |
| **Cross-survey coverage** | A local index brings together observations from different instruments, dates and bands. A track found in one survey can guide a search in another. |
| **Follow-up in both time directions** | Chronos predicts where a candidate could appear on earlier and later nights. When new measurements pass validation, it updates the predictions and searches again to extend the observed arc. |
| **Continued discovery during follow-up** | When both queues have work, the scheduler aims for two blind searches per follow-up. New fields still get searched while existing candidates are under review. |
| **Network-aware scheduling** | Speed tests and mirror selection help keep slow downloads from becoming the search bottleneck. Valuable observations can use a lower speed threshold. |
| **Bounded disk use for raw images** | The worker processes one group at a time. It saves measurements and candidate cutouts, then removes eligible originals after verification. You can search a collection larger than your available disk space over successive runs. |
| **Automated quality checks** | Chronos validates FITS files, filters stationary sources, fits motion across frames and checks [SkyBoT](https://ssp.imcce.fr/webservices/skybot/) for known objects. The dashboard flags tracks that need independent review. |
| **Free and open source** | The MIT license lets you inspect the algorithms, adapt the selection rules and share your changes. The search requires no cloud computing subscription. |

## Quick start on macOS

Use Python 3.9–3.12, SQLite with RTree support, curl and clang++. Version 1.0 was tested on macOS with Python 3.9. Install the Apple command line tools with `xcode-select --install` if clang++ is missing. The worker uses POSIX file locks. Native Windows support has not been tested.

Extract the ZIP into a writable folder. Open Terminal in the folder containing this README and run

```sh
python3 -m venv work/env
work/env/bin/python -m pip install -r requirements.txt
work/env/bin/python -B outputs/Chronos-M/server.py
```

Open the [local dashboard](http://127.0.0.1:18736). After setup, you can also double-click `Launch-Chronos.command` on macOS to start the server in the background.

1. **Check free space.** Keep 15 GiB free in addition to room for the current group and temporary files. A group may require several GiB.
2. **Choose Run 1 group** for a first search. A fresh installation displays 191 ZTF exposure IDs in 15 groups. Opening the dashboard builds the local index without downloading science images.
3. **Click Start search.** Chronos tests available routes, explores additional fields, downloads eligible groups and starts processing. The limit counts completed groups. Skipped or failed groups can cause additional attempts.
4. **Review the results.** Open Candidates and matches to inspect tracks and Cross-night links to compare nights. The Exposure index lets you check a position and date offline.
5. **Pause before quitting.** Wait for the worker to save its progress. Closing the browser tab leaves the worker running. For a foreground server, press Ctrl+C in Terminal after the worker stops.

The server listens on the loopback interface. Keep it on a trusted local machine and do not forward the port to the internet.

## How Chronos ranks survey data

Chronos makes two decisions before downloading a group. It estimates how useful the observations could be, then checks whether the connection can deliver them efficiently.

**Blind searches.** The score rewards more exposures, a longer observing span, longer median exposures and a fainter limiting magnitude when the archive reports one. Observations of the same field on other nights within 30 days also add weight. These factors help identify fields where a moving source might be detectable and where a second night could help verify its motion.

**High-priority blind searches.** To qualify for the lower download threshold, an independent group must meet stricter criteria. Version 1.0 applies this rule to eligible CFHT deep fields, DECam, Mosaic II and Mosaic3 groups. It requires at least 12 images in one supported band spanning 90 minutes or more, a median exposure of at least 300 seconds and another group in the same field on an adjacent night. Other eligible groups can still enter the standard queue.

**Candidate follow-up.** Chronos compares the predicted sky region at each exposure time with the image footprint. A single eligible exposure that could add evidence for a candidate gets priority, even if that night has too few images for an independent search.

For example, suppose a short track appears on Tuesday. One image from Monday covering the predicted position could extend the observation arc by a day. Chronos can queue that image for a targeted check while continuing to search unrelated fields. The priority score describes how useful the image could be. Confirming a detection still requires checking the pixels.

## Why test download speeds?

**Speed tests help keep network throughput from becoming the bottleneck in a search.** A slow image transfer can leave the processor idle while faster archives have useful observations ready. Chronos samples real image data on indexed routes, tries available mirrors, and monitors sustained throughput during downloads. It selects work by scientific priority and measured speed, regardless of where a server is located.

| Dashboard setting | Default | When it applies |
| --- | --- | --- |
| Standard minimum | 1 MiB/s | Routine blind searches |
| Priority minimum | 64 KiB/s | Potential candidate recovery and selected deep-field groups |
| Test speeds | On demand | Transfers small samples and previews scheduling without processing a group |

Repeated failures defer affected routes for the run. Very slow or unavailable priority jobs can be approved individually after switching networks. A manual override bypasses the speed threshold for that group. If a run finishes with zero groups, check **Speed tests and sources**, **Priority holds**, **Run log** and free space. A route without an indexed sample cannot be benchmarked yet.

## Automatic downloads by archive

Chronos builds a local exposure index from archive queries. Depending on the product, it requests a full frame, a detector image or a sky cutout. It checks FITS files before processing and supports partial downloads where the server accepts byte ranges.

| Archive or service | Products the software can request | Access and limits |
| --- | --- | --- |
| IRSA and the [China-VO mirror](https://casdc.china-vo.org/mirror/ZTF-images-field-792/) | ZTF science quadrants | Automatic. The bundled IDs cover field 792, CCD 01, quadrant 1. Catalog queries extend coverage. |
| STScI | Pan-STARRS1 warp cutouts | Automatic for matching warp records |
| NOIRLab Astro Data Lab | DECam, Mosaic, Mosaic II, Mosaic3, 90Prime and NEWFIRM cutouts | Automatic for supported calibrated image products |
| IRSA | PTF, iPTF, WISE, NEOWISE-R, 2MASS, 2MASS 6X and calibration images | Automatic. Spacecraft observations and coadds need additional review. |
| SkyMapper | DR4 FITS cutouts | Automatic for supported public records |
| CADC | CFHT MegaCam and WIRCam mosaics | Automatic for supported detector layouts |
| SDSS | DR17 wide fields and Stripe 82 frames | Automatic. The linker handles five-band drift scans separately. |
| ESO | VISTA, VST, VIMOS, HAWK-I and SOFI cutouts | Automatic for eligible products. Check combined exposures against the original observations. |
| Subaru HSC-SSP | PDR3 single-visit warps | Opt in with your own credentials. A Keychain preset can retrieve COSMOS images automatically. Terminal mode asks for a field and band. |

The table describes implemented download paths. Archive availability, field coverage, access policies and response formats vary. A catalog hit may lack usable pixels or enough neighboring observations for a blind search. Chronos queries a limited set of fields each run and retains the index for later runs.

**Release checks.** Live catalog queries returned usable records for Pan-STARRS1, NOIRLab, ZTF, SkyMapper, PTF, WISE, SDSS wide fields, VST, additional ESO cameras, 2MASS and CFHT MegaCam. MegaCam needed a retry. WIRCam timed out and VISTA queries returned errors or no eligible records. The download tests used simulated HTTP responses and synthetic FITS files. Full live image retrieval from every service remains unverified.

### Optional HSC access

Use `SetHSCAccount.command` to save or remove your account in macOS Keychain. Select **Include HSC**, choose a band or Terminal mode, then click **Start search**. The Terminal helper alone does not start an archive request. HSC access is checked when requesting images.

## How the search works

Chronos usually requires six or more exposures spanning at least 27 minutes. It extracts sources, rejects stationary detections, fits short tracks and checks catalog matches. The standard linker accepts apparent rates of 0.7–95 arcseconds per hour. SDSS five-band scans use a separate 60–180 arcseconds per hour filter.

**A candidate is a lead.** Check the pixels, timestamps, astrometry, background sources, detector artifacts and current ephemerides. Require independent observations before claiming a discovery. Short arcs can admit many orbits, and the search can miss very slow, very fast, faint or diffuse objects.

## Local data and privacy

The worker processes one group at a time. It can retain interrupted groups, measurements, source catalogs and candidate cutouts. Eligible originals are removed after processing and verification. Keep personal observations outside these managed directories.

| Path | Contents |
| --- | --- |
| `outputs/Chronos-M/data/` | Exposure index, archive metadata and images |
| `outputs/Chronos-M/results/` | Group results and summaries |
| `outputs/Chronos-M/review.json` | Candidate measurements for review |
| `outputs/Chronos-M/extended-arcs.json` | Extended tracks when new evidence is accepted |
| `work/chronos-m/` | Logs, checkpoints, temporary downloads and compiled linker |

Archive queries can disclose sky positions, times and exposure IDs to data providers. Remove credentials, private paths and unpublished candidate information before sharing logs. When upgrading from an earlier version, extract 1.0 into a fresh directory and keep previous research results separately.

## Offline tests

```sh
work/env/bin/python -B tests/run.py
```

Tests cover a clean dashboard startup, C++ compilation, synthetic moving-source recovery, catalog parsing, simulated PS1, PTF and ZTF downloads, FITS validation, retry and resume behavior, disk safeguards and failure isolation.

## License and attribution

The [MIT license](LICENSE) covers the software and documentation. The package contains public exposure identifiers and test fixtures. Survey images, catalogs and services remain subject to their providers’ access terms and acknowledgment requirements.
