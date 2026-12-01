# Pipeline summary

## Part 2: frequency table

52,500 rows (10,500 samples x 5 populations). See `frequency_table.csv`.

## Part 3: responders vs non-responders

Melanoma, miraclib, PBMC samples. Two-sided Mann-Whitney U per population, Benjamini-Hochberg FDR across the five, significant at q < 0.05.
`p_subject` repeats the test on per-subject mean frequencies.

| population | median_responders | median_non_responders | U | p | q | r | p_subject |
| --- | --- | --- | --- | --- | --- | --- | --- |
| b_cell | 9.43 | 9.79 | 459971 | 0.0557 | 0.139 | -0.050 | 0.346 |
| cd8_t_cell | 24.73 | 24.60 | 478176 | 0.639 | 0.639 | -0.012 | 0.622 |
| cd4_t_cell | 30.22 | 29.66 | 515276 | 0.0133 | 0.0667 | 0.064 | 0.0124 |
| nk_cell | 14.51 | 14.80 | 464546 | 0.121 | 0.202 | -0.040 | 0.127 |
| monocyte | 19.61 | 19.94 | 466510 | 0.163 | 0.204 | -0.036 | 0.264 |

Significant after FDR: **none**

Uncorrected p < 0.05: cd4_t_cell

![Boxplots](responder_boxplots.png)

## Part 4: baseline subset

Melanoma, miraclib, PBMC samples at time 0: 656 samples.

Samples by project:

| project | samples |
| --- | --- |
| prj1 | 384 |
| prj3 | 272 |

Subjects by response:

| response | subjects |
| --- | --- |
| responder | 331 |
| non-responder | 325 |

Subjects by sex:

| sex | subjects |
| --- | --- |
| male | 344 |
| female | 312 |

Average B cell count for melanoma male responders at time 0 (all sample types and treatments): **10206.15**
