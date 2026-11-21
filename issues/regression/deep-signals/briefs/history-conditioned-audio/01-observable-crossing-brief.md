# 1. Can a measured past distinguish two identical present crossings?

First slice of [history-conditioned audio prediction](../history-conditioned-audio-brief.md). Construct both records at the waveform level. The learner receives a mono mixture. The construction can inspect component stems to check the witness, while the graph builder sees only the declared measurements.

## Signal and information available

Use five successive, nonoverlapping rectangular blocks indexed by \(j=-3,-2,-1,0,1\), each of length 64. Write \(C_k[n]=\cos(2\pi kn/64)\). Two equal-amplitude fundamentals follow bins \(8+j\) and \(8-j\). For \(r\in\{-1,+1\}\) and fixed \(\gamma>0\), synthesize

\[
x_j^r=C_{8+j}+C_{8-j}+b_j\gamma C_{2(8+rj)},\qquad
b_{-1}=0,\quad b_j=1\text{ at the other four blocks}.
\]

The extra term is a second harmonic of one of the moving fundamentals. Its dropout at \(j=-1\) gives a common recent window. At \(j=0\) the two fundamental amplitudes add coherently. Keep that collision in the waveform. The generator describes a finite voiced-like crossing with blockwise tones.

The **present** is the pair of raw blocks \((-1,0)\). The **available history** is \((-3,-2)\). The **withheld response** uses only block \(1\). Define \(E_k(x)=|2\sum_{n=0}^{63}x[n]\exp(-2\pi i kn/64)/64|^2\), so \(E_k(C_k)=1\) for the positive non-Nyquist bins used here. Set

\[
Y=(E_{18}(x_1)-E_{14}(x_1))/\gamma^2 .
\]

## Proof obligations

1. Derive the two actual present blocks and prove they agree sample for sample across the two records. Derive \(Y=r\), equality of past total energies between records at each past time, and equality of the two histories' fundamentals. This makes loudness and the present waveform matched controls. Reuse the finite Fourier argument where practical. [Existing harmonic and quadrature witness](../wavelet-speakers/01-harmonic-measurements-brief.md)
2. Give the causal observation rule explicitly. The candidate bins \(2(8\pm j)\) and the crossing bin 16 are supplied by the measurement design. Read both candidates in each historical block and prove that exactly one has positive measured power. Half the displacement of the occupied bin gives the signed unit slope. In the common present, the peaks at 7 and 9 both meet bin 8, giving anchor slopes \(+1\) and \(-1\) in bins per block. Encode their orientations as dimensionless signs. Those signs coincide numerically with \(Y\) on this witness. The scoring code alone receives \(x_1\).
3. Export a graph builder with boundary vertices \(q,a_+,a_-\) and one historical vertex \(h\). Connect \(q\) to each anchor with weight \(c>0\). Connect \(h\) to \(q\) with weight \(u>0\) when extrapolating the observed upper ridge reaches bin 16 at time 0. Connect \(h\) to the anchor of matching measured slope with weight \(v>0\). Here \(c,u,v\) are declared conductance parameters. The **endpoint** of that last edge must follow from the measurements. Show that replacing the withheld block by any other block leaves every weight and endpoint unchanged.
4. Erase the upper harmonic from both historical blocks in both records while retaining the original target blocks. Define the rule at absent or tied candidates to supply no history edge. Prove identical available observations and opposite responses. For equally likely records, any present-and-erased-history predictor has mean squared loss at least 1, attained by zero. With the original history a measured sign rule obtains zero on the two noiseless records. Under a change of internal vertex names, verify that the selected endpoint and its observed anchor sign move together. Slice 2 establishes the corresponding claim for the harmonic prediction.

**Acceptance.** Supply the waveform declarations, bin-power identities, observation-to-graph theorem and loss witness. If changing the block size or bins simplifies reuse, give the replacement frequency table and check aliasing, dropout, energy matching and the score. Supplying \(r\) as a graph input would establish only an oracle graph result. The output for [slice 2](02-harmonic-history-influence-brief.md) is the measured endpoint and the common boundary data.
