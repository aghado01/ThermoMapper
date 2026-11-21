Yes. The closest match I found is **_Compressed Sensing & Sparse Filtering_**, edited by Avishy Y. Carmi, Lyudmila Mihaylova, and Simon J. Godsill (Springer, 2014). It combines general sparse-recovery methods with chapters specifically titled “Structured Sparse Bayesian Modelling for Audio Restoration” and “Sparse Representations for Speech Recognition.” It is an edited research collection, rather than a continuous textbook devoted entirely to audio. [link.springer](https://link.springer.com/book/10.1007/978-3-642-38398-4)

For your wavelet/audio direction, I would pair it with a mathematical foundation rather than expect one book to do both jobs.

## The books I would choose

| Book | What it gives you | Main limitation |
|---|---|---|
| *Compressed Sensing & Sparse Filtering* — Carmi, Mihaylova & Godsill, eds. (2014) | The most directly relevant application material here: structured Bayesian audio restoration and sparse representations for speech recognition, alongside general recovery methods.  [link.springer](https://link.springer.com/book/10.1007/978-3-642-38398-4) | A collection of research chapters, not a unified audio/speech course. |
| **_A Mathematical Introduction to Compressive Sensing_** — Simon Foucart & Holger Rauhut (2013) | A systematic, proof-oriented treatment of sparse recovery, measurement-matrix conditions, random matrices, greedy algorithms, and \(\ell_1\) minimization.  [users.math.msu](https://users.math.msu.edu/users/iwenmark/Teaching/MTH994/Holger_Simon_book.pdf) | Not audio-specific; its emphasis is recovery guarantees rather than implementation.  [dl.acm](https://dl.acm.org/doi/10.5555/2526243) |
| *A Wavelet Tour of Signal Processing: The Sparse Way*, 3rd ed. — Stéphane Mallat (2008) | The bridge from wavelets to sparse representations and dictionaries—the representation side of the problem you have been exploring.  [dl.acm](https://dl.acm.org/doi/10.5555/1525499) | Not a dedicated compressive-sensing or speech book. |

My recommendation: start with Foucart–Rauhut if your question is “under what assumptions can I recover a signal from fewer measurements?” Start with Mallat if it is “what representation exposes the structure of speech?” Use the audio/speech chapters in Carmi–Mihaylova–Godsill to connect those questions to applications. That division follows the books’ respective emphasis on recovery theory, sparse representations, and application-specific models. [link.springer](https://link.springer.com/book/10.1007/978-3-642-38398-4)

## The distinction that matters for your project

**Compressive sensing** and sparse audio modeling overlap, but they are not the same problem. Foucart–Rauhut explicitly distinguish compressive sensing from the broader field of sparse approximation. [users.math.msu](https://users.math.msu.edu/users/iwenmark/Teaching/MTH994/Holger_Simon_book.pdf)

The standard setup is

\[
x=D\alpha,\qquad y=Ax+e=AD\alpha+e,
\]

where \(D\) is a representation dictionary, \(\alpha\) is sparse or approximately sparse, and \(A\) takes fewer measurements than the ambient signal dimension. Recovery then depends on both the sparsity model and properties of the measurement operator—not simply on choosing a wavelet transform. [users.math.msu](https://users.math.msu.edu/users/iwenmark/Teaching/MTH994/Holger_Simon_book.pdf)

That separates two useful questions:

- If you already have recorded audio and want a compact, informative representation, the immediate problem is sparse approximation or representation learning.
- If you want to reconstruct audio from incomplete or deliberately reduced measurements, you are asking the more specifically compressive-sensing question. [users.math.msu](https://users.math.msu.edu/users/iwenmark/Teaching/MTH994/Holger_Simon_book.pdf)

For the multiresolution audio representations you have been discussing, I would therefore put the representation question first. An especially pertinent detail in Foucart–Rauhut is their discussion of redundant Gabor frames for audio and of separating harmonic components from short peaks: those are concrete reasons to study dictionaries and structured sparsity rather than assume that one fixed wavelet basis is the whole model. [users.math.msu](https://users.math.msu.edu/users/iwenmark/Teaching/MTH994/Holger_Simon_book.pdf)

## Access without another hard-to-find monograph

A full Foucart–Rauhut PDF is hosted on a Michigan State University faculty teaching page, so you can inspect the mathematical treatment before buying it. Search for the exact title plus “Iwen MSU.” [users.math.msu](https://users.math.msu.edu/users/iwenmark/Teaching/MTH994/Holger_Simon_book.pdf)

These are foundational references from 2008–2014, not newly published surveys of the current frontier. I would recommend them for their theoretical coverage—not label them, by themselves, a state-of-the-art account of modern audio modeling. [link.springer](https://link.springer.com/book/10.1007/978-3-642-38398-4)

