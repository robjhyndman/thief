## R CMD check results

0 errors | 0 warnings | 0 notes

## Submission notes

* This release removes the dependency on the 'hts' package; reconciliation is now done internally using 'Matrix'.
* 'ggplot2' has moved from Imports to Suggests.

## Reverse dependencies

We checked all 4 reverse dependencies (forecastHybrid, modeltime, nnfor, tsutils) against the new version of this package. All passed R CMD check with status OK.
