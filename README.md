# Chronos Survey 1.0

**Chronos automatically finds and downloads survey images to search for moving objects.** Start a run in the local dashboard and Chronos queries public archives, groups exposures by sky position and time, downloads eligible images, and links detections into short tracks. It checks known objects with [SkyBoT](https://ssp.imcce.fr/webservices/skybot/) and looks for additional observations on earlier and later nights.

[Download version 1.0](https://github.com/AstrozetaPro/chronos-survey/releases/download/v1.0/chronos-survey-v1.0.zip) · [Release notes](https://github.com/AstrozetaPro/chronos-survey/releases/tag/v1.0) · [MIT license](LICENSE)

The search runs locally in Python and C++17. It needs no GPT account, API key or cloud compute subscription. Public sources work without manually collecting image links. Subaru HSC is optional and requires an account.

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

## Why test download speeds?

**Speed tests help keep network throughput from becoming the bottleneck in a search.** A slow image transfer can leave the processor idle while faster archives have useful observations ready. Chronos samples real image data on indexed routes, tries available mirrors, and monitors sustained throughput during downloads. It selects work by scientific priority and measured speed, regardless of where a server is located.

| Dashboard setting | Default | When it applies |
| --- | --- | --- |
| Standard minimum | 1 MiB/s | Routine blind searches |
| Priority minimum | 64 KiB/s | Potential candidate recovery and selected deep-field groups |
| Test speeds | On demand | Transfers small samples and previews scheduling without processing a group |

An exposure that could extend a candidate track qualifies for priority even when it is the only useful image that night. Independent priority searches have stricter criteria, including at least 12 images spanning at least 90 minutes, a median exposure of at least 300 seconds and adjacent-night coverage in an eligible deep field.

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

Candidates trigger searches for matching exposures before and after the detection window. When additional measurements pass the checks, Chronos updates the predicted positions and searches again. When both queues have eligible work, the scheduler aims for two independent blind searches per follow-up.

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
