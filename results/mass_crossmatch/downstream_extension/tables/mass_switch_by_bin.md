# Mass Switch by Bin

- `reference_catalog=kids` groups by the original KiDS bin.
- `reference_catalog=dr5` groups by the DR5 `LOG_MSTAR_BEST` bin, including `out_of_range` when present.

| reference_catalog | mass_bin | n | mass_bin_switch_fraction | size_switch_fraction_6p5 | both_fraction_6p5 | size_only_fraction_6p5 | mass_only_fraction_6p5 | size_switch_fraction_5p5 | both_fraction_5p5 | size_only_fraction_5p5 | mass_only_fraction_5p5 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| kids | 10.2-10.5 | 122,987 | 58.805% | 7.220% | 5.019% | 2.201% | 53.785% | 15.407% | 11.716% | 3.691% | 47.089% |
| kids | 10.5-10.8 | 131,906 | 49.055% | 17.835% | 11.357% | 6.479% | 37.698% | 28.565% | 18.164% | 10.401% | 30.890% |
| kids | 10.8-11.1 | 60,766 | 23.309% | 26.268% | 6.749% | 19.519% | 16.560% | 22.348% | 4.957% | 17.391% | 18.352% |
| dr5 | 10.2-10.5 | 59,282 | 14.536% | 6.199% | 1.633% | 4.566% | 12.903% | 9.833% | 2.174% | 7.658% | 12.361% |
| dr5 | 10.5-10.8 | 127,587 | 47.330% | 10.845% | 4.147% | 6.698% | 43.183% | 19.355% | 8.602% | 10.753% | 38.728% |
| dr5 | 10.8-11.1 | 108,989 | 57.242% | 23.709% | 12.826% | 10.883% | 44.415% | 32.051% | 22.355% | 9.696% | 34.887% |
| dr5 | out_of_range | 19,801 | 100.000% | 25.332% | 25.332% | 0.000% | 74.668% | 24.004% | 24.004% | 0.000% | 75.996% |