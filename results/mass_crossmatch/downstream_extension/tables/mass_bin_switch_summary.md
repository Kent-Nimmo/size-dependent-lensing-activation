# Mass-Bin Switch Summary

- Rows are grouped by KiDS mass bin and show where the same matched objects land under DR5 `LOG_MSTAR_BEST`.
- `out_of_range` means the DR5 value falls outside the paper bin interval `[10.2, 11.1)`.

| kids_mass_bin | dr5_mass_bin | n | fraction_of_all | fraction_within_kids_bin | switch_flag |
| --- | --- | --- | --- | --- | --- |
| 10.2-10.5 | 10.2-10.5 | 50,665 | 16.051% | 41.195% | False |
| 10.2-10.5 | 10.5-10.8 | 54,129 | 17.148% | 44.012% | True |
| 10.2-10.5 | 10.8-11.1 | 9,825 | 3.113% | 7.989% | True |
| 10.2-10.5 | out_of_range | 8,368 | 2.651% | 6.804% | True |
| 10.5-10.8 | 10.2-10.5 | 8,549 | 2.708% | 6.481% | True |
| 10.5-10.8 | 10.5-10.8 | 67,200 | 21.289% | 50.945% | False |
| 10.5-10.8 | 10.8-11.1 | 52,562 | 16.652% | 39.848% | True |
| 10.5-10.8 | out_of_range | 3,595 | 1.139% | 2.725% | True |
| 10.8-11.1 | 10.2-10.5 | 68 | 0.022% | 0.112% | True |
| 10.8-11.1 | 10.5-10.8 | 6,258 | 1.983% | 10.299% | True |
| 10.8-11.1 | 10.8-11.1 | 46,602 | 14.763% | 76.691% | False |
| 10.8-11.1 | out_of_range | 7,838 | 2.483% | 12.899% | True |