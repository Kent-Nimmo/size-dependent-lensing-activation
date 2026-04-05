# KiDS-DR5 Cross-Match Summary

## Overlap
- KiDS total: `420,678`
- DR5 total: `9,205,536`
- Unique good matches: `315,659`
- KiDS ambiguous: `116`
- KiDS unmatched: `104,903`
- Unique-good overlap relative to KiDS: `75.036%`
- Unique-good overlap relative to DR5: `3.429%`

## Radius Sensitivity
| Radius (arcsec) | KiDS with any match | Unique good matches | KiDS with >1 DR5 candidate | DR5 with >1 KiDS candidate |
| ---: | ---: | ---: | ---: | ---: |
| 0.5 | 315,340 | 315,320 | 14 | 9 |
| 1.0 | 315,775 | 315,659 | 97 | 28 |
| 2.0 | 316,435 | 312,926 | 3,207 | 756 |

## Size Comparison
- Median KiDS size: `4.864` kpc
- Median DR5 size: `5.569` kpc
- Median offset (DR5 - KiDS): `0.746` kpc
- MAD offset: `0.348` kpc
- Median fractional offset: `16.091%`
- Median ratio DR5/KiDS: `1.161`
- Pearson r: `0.790`
- Spearman rho: `0.899`
- Mass-bin agreement fraction: `53.205%`

## Compact Summary Table
| Sample | N matched | Median offset (kpc) | MAD offset (kpc) | Switch @ 6.5 kpc | Switch @ 7.0 kpc |
| --- | ---: | ---: | ---: | ---: | ---: |
| overall | 315,659 | 0.746 | 0.348 | 15.323% | 11.569% |
| 10.2–10.5 | 122,987 | 0.650 | 0.322 | 7.220% | 4.877% |
| 10.5–10.8 | 131,906 | 0.818 | 0.367 | 17.835% | 12.554% |
| 10.8–11.1 | 60,766 | 0.826 | 0.353 | 26.268% | 22.973% |

### Threshold 6.5 kpc

- Overall matched sample: `315,659`
- Both below: `71.930%`
- Both above: `12.747%`
- KiDS below → DR5 above: `14.631%`
- KiDS above → DR5 below: `0.692%`
- Total switch fraction: `15.323%`

| KiDS mass bin | N matched | Below→Above | Above→Below | Total switch |
| --- | ---: | ---: | ---: | ---: |
| 10.2–10.5 | 122,987 | 6.393% | 0.828% | 7.220% |
| 10.5–10.8 | 131,906 | 17.039% | 0.797% | 17.835% |
| 10.8–11.1 | 60,766 | 26.079% | 0.189% | 26.268% |

### Threshold 7.0 kpc

- Overall matched sample: `315,659`
- Both below: `80.563%`
- Both above: `7.869%`
- KiDS below → DR5 above: `11.121%`
- KiDS above → DR5 below: `0.448%`
- Total switch fraction: `11.569%`

| KiDS mass bin | N matched | Below→Above | Above→Below | Total switch |
| --- | ---: | ---: | ---: | ---: |
| 10.2–10.5 | 122,987 | 4.357% | 0.520% | 4.877% |
| 10.5–10.8 | 131,906 | 12.057% | 0.497% | 12.554% |
| 10.8–11.1 | 60,766 | 22.779% | 0.194% | 22.973% |

