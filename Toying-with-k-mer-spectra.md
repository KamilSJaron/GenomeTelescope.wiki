### Exercise 1: Looking at k-mer spectra

First, get k-mer spectra.

```
mkdir histograms
wget https://raw.githubusercontent.com/KamilSJaron/genomescope/master/analysis/real_data/springtails/WW5-3_k21_truncated.hist -O histograms/WW5-3_k21_truncated.hist
# or alternatively
curl https://raw.githubusercontent.com/KamilSJaron/genomescope/master/analysis/real_data/springtails/WW5-3_k21_truncated.hist > histograms/WW5-3_k21_truncated.hist
```

Open R, load k-mer spectra a plot it naively (you will see nearly nothing)

```
kmer_spectra <- read.table('histograms/WW5-3_k21_truncated.hist', col.names = c('coverage', 'frequency'))
plot(kmer_spectra$coverage, kmer_spectra$frequency)
```

That's because the number of error k-mers with coverage = 1 is orders of magnitude higher bar compared to any other coverage. Fast way around is subsetting the k-mer spectra for all but a first few values

```
cov_range <- 3:100
plot(kmer_spectra$coverage[cov_range], kmer_spectra$frequency[cov_range]) 
```

There you go, k-mer spectra. It's a not the nicest plot ever, but you can see stuff about your sequencing already. You can see the error peak (even though you removed the first few values) and you can see the 1n peak and the 2n peak.

Q: What do you think is 1n coverage? Approximately?

### Exercise 2: Simple genome model

Now, let's fit there a simple model.

```
x <- kmer_spectra$coverage[cov_range]
y <- kmer_spectra$frequency[cov_range]
k <- 21

m1 <- nls(y ~ ((2*(1-(1-r)^k)) * dnbinom(x, size = kmercov   / bias, mu = kmercov    ) + 
               ((1-r)^k)        * dnbinom(x, size = kmercov*2 / bias, mu = kmercov * 2)) * length,
          start = list(r = 0, kmercov = 15, bias = 0.5, length = 300e6),
          control = list(minFactor=1e-12, maxiter=40))
```

Assuming you still have the kmer spectrum plotted, let's add this model over it.

```
lines(predict(m1, response = T) ~ x)
```

Does it look like a good fit? Now, check the fitted parameters.

```
summary(m1)
```

What is the estimated coverage? Genome size? Heterozygosity? Now, look at the GenomeScope fit of the same [k-mer specturm](http://qb.cshl.edu/genomescope/analysis.php?code=VYj7kkZ5Qvy0ZFEJDZbZ). Do the estimates correspond, at least moreless? Which are the same and which are less accurate? Could you explain why?