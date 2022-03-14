GenomeTelescope is meant to be a suite that extends the functionality of GenomeScope. However, if it is suppose to extend the functionality, it's ought to be able to run the GenomeScope too. We included the original GenomeScope model too and here is a demonstration how the model can be run.

```{R}
library('GenomeTelescope')

female_springtail_histogram <- read.table('data/springtails/WW5-3_k21_truncated.hist', header=FALSE)

female_model <- genomescope(female_springtail_histogram, 'data/springtails/WW5-3')
```
