# A mechanical model of sequencing reads

seqspec declares the nominal structure of a sequencing library. seqcheck compares observed FASTQ records with that declaration. This document defines the states and mechanical edits that connect the two.

The model describes what changed in a read. It does not claim why the change happened. A linker mismatch is an observation. A ligation failure is one possible explanation.

## 1. Sequence constraints

Let the nucleotide alphabet be

\[
\Sigma = \{A,C,G,T,N\}.
\]

A leaf region `i` has an allowed set of strings \(A_i \subseteq \Sigma^*\).

- A concrete fixed region has one allowed sequence.
- An onlist region has the sequences in its declared list.
- A random region allows every sequence supported by its alphabet and length bounds.

This reduction is exact for concrete, fixed-length regions. IUPAC patterns, variable-length regions, and joined regions still define allowed sets, but not necessarily finite lists. A random region declares support. It does not declare that all supported strings are equally likely.

Each realized region is

\[
R_i = (id_i, o_i, A_i, x_i),
\]

where \(o_i\) is its orientation and \(x_i\) is its realized nucleotide string. Flipping a region changes its molecule-oriented sequence from \(x_i\) to \(rc(x_i)\) while retaining its identity and position.

## 2. Molecules and flanking sequence

A realized molecule is an ordered word of oriented regions:

\[
W = R_1R_2\ldots R_k.
\]

Linearization concatenates their molecule-oriented sequences. The model also includes left and right flanking sequence:

\[
T = f_L\,\mathrm{linearize}(W)\,f_R.
\]

The flanks are explicit because a fixed-cycle read can continue beyond a deleted region or beyond the declared molecule. seqspec need not know the flank sequence for seqcheck to report that declared regions shifted; the formal state only needs to represent that sequence can exist there.

## 3. Read geometry

A realized read geometry is

\[
g=(u,s,m),
\]

where `u` is the left coordinate of the molecule window, `s` is the emitted strand, and `m` is the number of sequenced bases. Its FASTQ sequence is

\[
P_g(T)=
\begin{cases}
T[u:u+m] & s=+\\
rc(T[u:u+m]) & s=-.
\end{cases}
\]

FASTQ strings are always written 5' to 3' from left to right.

A primer occupies the half-open interval \([a,c)\). Primer identity is declared assay metadata. It implies one of two geometries for a fixed read length `m`:

\[
g_+=(c,+,m), \qquad g_-=(a-m,-,m).
\]

These are two different molecule windows. Sequencing the opposite strand from the same primer therefore changes both `u` and `s`.

By contrast, flipping the strand of one fixed window changes only `s`:

\[
P_{(u,-s,m)}(T)=rc(P_{(u,s,m)}(T)).
\]

This is the operation called a same-window read reverse complement. With `n` primers, there are at most `2n` primer-direction candidates before molecule-boundary and chemistry constraints are applied.

## 4. Observed records

An observed FASTQ record is

\[
F=(y,Q), \qquad |y|=|Q|,
\]

where `y` is the called sequence and `Q` is its quality vector. A valid insertion or deletion at this layer acts on base-quality pairs. Quality-only insertion and deletion are not valid FASTQ operations.

A dataset is a multiset of valid FASTQ records. Relations such as mate pairing and shared-region overlap are stored separately because file ordering or record identifiers can be corrupted without changing record bytes.

## 5. Source state

Each interval of an observed record has a source molecule identity. Most reads have one source interval. A chimera has at least two proper intervals assigned to different source molecules. A foreign-source read assigns the complete interval to a source outside the declared assay population.

The source pool also records molecule copy number. Changing source multiplicities can change observed sequence diversity without changing any source sequence.

Source identity is latent: seqcheck can detect disagreements compatible with a source change, but it cannot recover the physical cause from one metric alone.

## 6. Mechanical basis

The registry uses one basis for each state. The basis is minimal at the chosen scientific abstraction, not minimal in the strict string-edit sense. For example, substitutions can be written as deletion followed by insertion, but substitution is retained because it changes identity while preserving length. Region permutation is retained for the same reason.

| State | Primitive edits | Named derived edits |
| --- | --- | --- |
| Nucleotide string | substitution, insertion, deletion | replacement, reversal, reverse complement, insertion under fixed projection |
| Oriented region word | insertion, deletion, permutation, orientation flip | replacement, duplication |
| Read geometry `(u,s,m)` | start shift, strand flip, length change | alternate primer, truncation, same-window reverse complement, same-primer opposite-strand projection |
| FASTQ record `(y,Q)` | quality substitution, base-quality pair insertion, base-quality pair deletion | none |
| Source state | segment reassignment, molecule copy-number change | chimera, foreign-source read, diversity collapse |
| FASTQ multiset | record insertion, record deletion | record replacement, record duplication |
| Record relations | link insertion, deletion, substitution | relation reassignment |
| File/read assignments | binding insertion, deletion, substitution | file swap |
| seqspec declaration | node insertion, deletion, value substitution, child permutation | none |

Nucleotide edits carry an explicit domain. Molecule edits occur before projection. Read-call edits occur in the observed sequence. These operations can produce similar FASTQ strings, but their length and clipping rules differ.

## 7. Fixed-cycle molecule edits

Figure 2 and the forward benchmark apply nucleotide and region edits to the molecule, then retain the same physical primer, sequencing direction, and cycle count unless the operator explicitly changes projection. The primer interval moves with edits that precede it in molecule coordinates. Recompute `g` from that updated interval; do not freeze the left coordinate `u`.

For example, the molecule `CCAAGCTTACGG` with primer `[10,12)` and an 8-base negative read emits `GTAAGCTT`. Inserting `T` at molecule coordinate 7 yields `CCAAGCTTTACGG`. The primer moves to `[11,13)`, so the new read is `GTAAAGCT`. Holding `u=2` fixed instead would emit `TAAAGCTT`, which is a different experiment.

- An insertion inside the sequenced interval shifts later read-oriented regions and clips the same number of terminal read bases.
- A deletion inside that interval shifts later read-oriented regions toward the start and exposes explicitly supplied continuation bases. That context is on the molecule's right for a positive read and left for a negative read.
- A FASTQ base-quality pair insertion lengthens the observed record instead. It is a different operation.

This convention is used for every fixed-length row in Figure 2A.

## 8. Offset sign

For a molecule-coordinate window translation, define `Start(delta)` by

\[
u' = u + \delta.
\]

seqcheck reports constrained-sequence offset as the observed motif coordinate minus its declared read coordinate. Under this convention:

\[
\mathrm{offset}=
\begin{cases}
-\delta & s=+\\
+\delta & s=-.
\end{cases}
\]

The FASTQ simulator instead takes a read-oriented displacement `d`: positive means advancing in the sequencing direction. Its molecule-window shift is `delta=d` on the positive strand and `delta=-d` on the negative strand. The reported motif offset is therefore `-d` on either strand. We call this `ReadStart(d)` to distinguish it from `Start(delta)`.

A `t`-base prefix insertion with terminal clipping has the same region-coordinate effect as `ReadStart(-t)`: offset `+t`. Full sequence equivalence also requires the same inserted/upstream context; matching offsets alone does not establish the same mechanical event.

Selecting another primer on the same strand is a start shift restricted to declared primer coordinates. Sequencing the opposite strand from the same primer is a strand flip composed with a start shift from `c` to `a-m`.

## 9. Discrepancies are not causes

seqcheck reports discrepancies between reads and the declaration. A discrepancy can be compatible with several operators.

For example, a fixed linker observed two bases late can result from a molecule insertion, a region insertion, an upstream read-start shift, a source change, or an incorrect declaration. seqcheck establishes the displacement. Experimental context is required to identify its cause.

The same evidence can also be produced by changing the read or changing the declaration. The forward paper benchmark therefore holds seqspec fixed and perturbs reads or their source state. Declaration sensitivity is a separate analysis.

## 10. Random-region entropy

For canonical observations with counts \(n_j\) among `N` reads, seqcheck computes plug-in Shannon entropy

\[
\hat H=-\sum_j \frac{n_j}{N}\log_2\frac{n_j}{N}.
\]

The largest entropy any count vector can attain is bounded by both sample size and sequence space. This is a finite-sample upper bound, not the expected entropy of uniform sampling. Uniform sampling has collisions and its expected plug-in entropy is lower.

seqcheck therefore treats entropy as an interpretation metric. It reports the finite-sample upper-bound fraction and a separate uniform-sampling reference. The uniform reference is exact in sparse sequence spaces and uses the standard first-order finite-sample approximation in densely sampled spaces. A future pass/fail comparison must name its prior. A random seqspec region alone does not justify a uniform prior.

## 11. Forward and inverse problems

The forward problem holds the declaration fixed, applies a bounded mechanical edit, and predicts which seqcheck metrics can change. The enumerator implements this problem.

The inverse problem starts from observed discrepancies and proposes compatible declarations or edits. It cannot be unique when two operations are observationally equivalent. Important equivalence classes include alternate primer versus constrained start shift, prefix insertion versus upstream start shift, fixed versus singleton onlist, and read edits versus declaration edits.

A future seqspec inference method should return these equivalence classes rather than claim one unsupported cause.

## 12. Formal checks

The Lean companion proves properties of the definitions, including:

- reverse complement is an involution;
- region orientation flip reverse-complements the region sequence;
- read geometry is `(start, strand, length)`;
- same-window strand flip reverse-complements the emitted FASTQ string;
- same-primer positive and negative reads use different windows;
- molecule-window shifts have strand-dependent offset signs, while read-oriented shifts have offset `-d` on either strand;
- region deletion linearizes to base deletion;
- region duplication linearizes to insertion of the copied sequence;
- paired FASTQ insertions and deletions preserve equal sequence and quality lengths;
- fixed-length insertion clips an equal number of terminal bases;
- additive QC totals change linearly with the number of altered reads.

These proofs check the mathematics of the model. They do not prove that a seqspec is biologically correct or that the registry contains every possible laboratory failure.

`scripts/forward_molecule.py` independently edits molecule coordinates, moves the primer interval, and projects a read. The forward runner compares every altered sequence with this oracle. Literal examples test both strands, unequal region lengths, primer exclusion, and missing context. Inspection outputs label the local molecule scaffold and synthetic continuation explicitly; they do not claim to reconstruct unobserved biological sequence.
