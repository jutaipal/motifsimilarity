# motifsimilarity

Measures the similarity of two PWMs.

    motifsimilarity [options] pwm1.pfm pwm2.pfm [gapped] k1 [k2]

Both distances are now reported on every run: the cosine angle correlation of the k-mer score vectors, as
before, and the column statistic below.

## The column statistic (new in v3.1)

A cosine cutoff answers the wrong question for deduplication. It merges motifs that differ at a few bases -
ETS class I and class II collapse into one - and it splits replicates of the same motif when they are counted
to different depths. On a resampled copy of one motif the gapped cosine is 0.56, while the motifs are the same.

The column statistic asks whether any single column differs beyond sampling noise. The matrices are aligned
(every offset, both strands, best sum of per-column agreement), then each aligned column is tested:

    z_j     = max_b |f1_jb - f2_jb| / sd,   sd = sqrt(f(1-f) (1/N1 + 1/N2)),  f pooled, N the column counts
    shift_j = max_b |f1_jb - f2_jb|

The motifs differ when at least one column has z_j >= 4 and shift_j >= 0.25 - that is, a difference both
larger than its own sampling error and large enough to matter biologically. Output:

    differ              yes / no
    columns_differing   columns passing both tests
    max_z, max_shift    the largest values seen
    overlap, offset, strand   the alignment used

The matrices must be counts (as written by localmax-motif and autoseed), tab or space separated, four rows in
A, C, G, T order; the counts are what make the sampling error meaningful.
