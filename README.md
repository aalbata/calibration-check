# Calibration check for malware detectors

A web page that measures how well a malware detector's probabilities match observed
malware frequencies over time and applies the decision procedure of the article
"Temporal Calibration Failure and Delayed Recalibration in Malware Detection" by
Ali Al Bataineh, Munther Gdeisat, Ali Aburomman, Suleiman Almasri, Abdulsalam
Alarabeyyat and Akram Alkouz (IEEE Access, vol. 14, 2026,
https://doi.org/10.1109/ACCESS.2026.3756572).

Open the page: https://aalbata.github.io/calibration-check/

All calculations run in the browser. The file you select is read on your computer and
is not uploaded, and the page loads no external scripts, fonts or other resources.

## Use

1. Open the page.
2. Select a CSV file, or load one of the two examples.
3. Check the role of each period, set the label delay, and run the check.

### Input file

One row per sample, with a header row. Column names are not case sensitive.

| Column | Content |
|---|---|
| `period` | Time period of the sample, for example `2024-03`. Periods are ordered alphabetically, so use a sortable format. |
| `label` | 1 for malware, 0 for benign. |
| `score` or `prob` | A log-odds (logit-scale) score, or a probability between 0 and 1. |
| `role` (optional) | `calibration`, `development` or `deployment`. |
| `family` or `cluster` (optional) | Group of related samples, used only by the optional stability assessment. `family` holds the malware family and is read for malware samples only. `cluster` holds any other grouping and is used instead when both columns exist. Leave the cell empty for a sample without a group, because any text, such as unknown, names a group. |

The calibration window is the labeled data on which the probability map is fitted
before deployment, development periods follow it, and deployment periods are the later
periods whose labels have arrived. Roles can be assigned or changed on the page.

The page checks the file before it calculates.

- A row is read only when its period is not empty, its label is 0 or 1, and its score
  or probability is a written number. An empty cell is never read as zero. Rows that
  fail are left out and reported with their line in the file.
- The roles must follow the order calibration, development, deployment in time. The
  page does not run when a period is assigned to an earlier role than a period before
  it, and it names the periods concerned.
- When a development period or the first deployment period holds samples of one class
  only, the page reports insufficient data and gives no recommendation.
- A period with too few samples per bin for its calibration error to be read is marked
  as sparse and listed next to the recommendation. When no bin of a period can be used,
  its error is shown as n/a in every output, and averages over periods are shown only
  when every period entered them.
- With the map set to none, the values are used as given, and the page reports no
  refits and no labels used for them.

### Output

- The recommended action, with each question of the decision procedure of the article
  (its Fig. 6) and the quantities behind the answer.
- Per period: sample count, malware share, AUC, the debiased squared calibration error
  (DSCE) and its square root (RMSCE), and the calibration intercept and slope.
- Slot-averaged RMSCE and DSCE on the deployment periods when the map is never refitted
  or refitted every one, two or three periods, with the labels each schedule uses.
- A CSV export of the per-period values.

### Decision stability (optional and exploratory)

The page applies the procedure to point estimates without a margin, so any difference
between two compared values decides the answer, even when both values print alike. The
button "Assess decision stability" below the results shows how much the recommended action
depends on sampling variation and on small changes in how the data are used. It gives a 95%
interval for every comparison that the procedure reached, the number of 2,000 resamples that
lead to each action, and the action when one development period is left out or when samples
on a bin edge are counted in the bin above the edge. It also names compared values that
print alike. With a `family` or `cluster` column, related samples are resampled together.
Without such a column, as in the two examples, the intervals can be several times too
narrow, and the page shows a warning. The results can be saved as a CSV file.

This assessment is not part of the procedure in the article and was not evaluated there. It
never changes the recommended action, and nothing is computed until the button is pressed.
It was checked on simulated data with known values, not on detectors in use. An unresolved
answer means that another sample of the same size could give the other answer, and the number
of resamples that agree is not the probability that the action is right. The methods and the
simulation results are described in `app/README.md` of the main repository.

## Scope

The page applies the procedure with point estimates, with the first deployment period
standing for the first period whose labels have arrived. The procedure was derived from
the BODMAS and LAMDA corpora and has not been validated prospectively. The page
implements three of the six probability maps of the article and fixed refit schedules.
Isotonic regression, beta calibration, scaling-binning, drift-triggered refits and the
bootstrap of the article are available in the Python code of the main repository only.
The optional stability assessment is a separate calculation.

## Source and documentation

`index.html`, `calibration.js`, `examples.js` and `stability.js` are copies of the `app/`
folder of https://github.com/aalbata/temporal-calibration-malware, the repository of the
article. That repository holds the analysis code and saved outputs, the full description
of this page (`app/README.md`), the script that writes the two examples, the test that
compares the calculations of the page with the Python implementation, and the checks and
simulations of the stability assessment. The button "Run the self-check" on the page
repeats part of the comparison with the Python implementation in the browser.

To run the page without a network connection, download this repository, run
`python -m http.server 8000` in its folder, and open `http://localhost:8000`.

## License

The MIT License (see `LICENSE`) covers the code. The two examples contain model scores
and labels derived from BODMAS and LAMDA. They are provided to demonstrate the page,
are not covered by the MIT License, and remain subject to the terms of those datasets.

## Citation

If you use the page, please cite the article and the main repository (see `CITATION.cff`).

A. Al Bataineh, M. Gdeisat, A. Aburomman, S. Almasri, A. Alarabeyyat, and A. Alkouz,
"Temporal Calibration Failure and Delayed Recalibration in Malware Detection,"
*IEEE Access*, vol. 14, 2026, doi: [10.1109/ACCESS.2026.3756572](https://doi.org/10.1109/ACCESS.2026.3756572).

```bibtex
@article{albataineh2026temporal,
  author  = {Al Bataineh, Ali and Gdeisat, Munther and Aburomman, Ali and
             Almasri, Suleiman and Alarabeyyat, Abdulsalam and Alkouz, Akram},
  title   = {Temporal Calibration Failure and Delayed Recalibration in Malware Detection},
  journal = {IEEE Access},
  volume  = {14},
  year    = {2026},
  doi     = {10.1109/ACCESS.2026.3756572}
}
```
