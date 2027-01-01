# Geometry of Topological Excitations

**Ningyi Li** · Three research preprints

What can a laboratory infer from the geometry of the region in which it operates? These papers start with time composition, disjoint placement and the possibility of repeating an experiment in a larger region. A disk tests the mobility of an excitation. An annulus tests its winding. A disconnected region tests whether a charge can pass between components.

| Paper | Read | Source | Main question |
| --- | --- | --- | --- |
| I | [Local Processes, Braiding, and Planar Excision](01-geometric-axioms.pdf) | [LaTeX](src/01-geometric-axioms.tex) | When do disk experiments generate all planar operations? |
| II | [Local Responses of Supported Gapped Loops in the Toric Code](02-supported-loops.pdf) | [LaTeX](src/02-supported-loops.tex) | Which local actions can a gapped loop leave behind? |
| III | [Transparent Charges, Regional Operations, and the Defect of Gluing](03-transparent-charges.pdf) | [LaTeX](src/03-transparent-charges.tex) | How many regional systems share one pointed disk theory? |

## Results and reading guide

**I.** Section 2 lists the assumptions and separates the optional invertibility and winding tests. Disk enlargement produces coherent motion. Positivity, finite generation and separation by exterior vacuum matrix elements give duals. Independent simple windings let one construct charge projectors and prove the comparison with ribbon diagrams. The geometric skein gluing theorem then gives planar excision. Section 7 compares a class of endpoint instructions with [Xue's two axioms](https://arxiv.org/abs/2412.07653) and gives an obstruction to the reverse extension.

**II.** The main theorem classifies projective spectral-flow actions on states clean in a collar of a proper subsurface $R$ of the torus. This retains probes outside the tested region. With convergent crossing readings the group is

$$
\mathcal G(R)\simeq H_1(R;\mathbb Z_2\oplus\mathbb Z_2).
$$

Section 5 distinguishes weakly perturbed base points from loops confined to a convex gapped neighborhood. For a general admissibly connected endpoint the construction of all labels permits sublinearly growing range. The appendices recover the finite point processes from local vacuum tests and give an exactly gapped counterexample to a strict reduced-support rule. Equality of responses is a coarser question than homotopy of Hamiltonian paths.

**III.** Here $R$ denotes the radical of the full winding pairing on a finite charge group $A$. At fixed marked disk data, the regional operations in the stated uniform planar setting are classified by

$$
T_{\mathrm{s}}\le T_{\mathrm{n}}\le K\le R.
$$

The first two groups govern separated and nested charge transfers. The third is invisible to every allowed annular probe. For a disk with $h$ holes cut into two disks, the comparison on blank endomorphisms has

$$
(\dim\mathrm{source},\ \mathrm{rank},\ \dim\mathrm{target})
=\bigl(|A/T_{\mathrm{s}}|^h,\ |A/R|^h,\ |A/K|^h\bigr).
$$

**A short route through the examples.** Start with the four-by-four winding table in Paper I, Section 8. Next read the crossing estimate in Paper II, Section 3. Then compare the four rows for a symmetric binary charge in Paper III, Section 7. Two choices of allowed experiments in the same toric code give different rows. Counting regional systems therefore differs from counting Hamiltonian phases.

## Reproducing the examples

Run from this directory using Python 3.9 or newer with NumPy installed. No network access is needed for the calculations.

~~~sh
python3 -B verify.py
~~~

| Check | What it tests |
| --- | --- |
| [Disk experiments](checks/check_disks.py) | All 128 neutral inputs and 49 ordered instruction pairs of the two junctions, the triangle obstruction, and small projector identities |
| [Crossing labels](checks/check_response.py) | Primal and dual intersection data on square cellulations, filling a hole, a punctured torus and the electric-magnetic permutation |
| [Readout calculator](checks/probes.py) | Fourier inversion, 341 synthetic crossing records and rejection of an incompatible phase |
| [Weak-field example](checks/check_chain.py) | Row symmetries, the half-chain support calculation, small spectra and reflection matrices, with a higher-precision check of small pivots |
| [Regional classification](checks/check_flags.py) | Flag orbits, 3,366 labeled forests and direct ranks of gluing matrices over a finite field containing the required roots of unity |
| [Probe extensions](checks/check_extensions.py) | Prime-index extension steps in 80 small quadratic groups with exact rational phases |

The scripts check finite examples. General statements and their hypotheses are in the proofs.

### Trying two coherent readouts

The first example reconstructs Wilson coefficients from the four background amplitudes in the order $0,e,m,e+m$. The second reads two holes, with an electric crossing followed by a magnetic crossing at each hole.

~~~sh
python3 -B checks/probes.py reconstruct 1 -1 1 -1
python3 -B checks/probes.py decode 0.99 -0.98 -1.02 -1 --error 0.05
~~~

The first gives coefficient one on $m$ and zero elsewhere. The second returns `e em`. The error bound is supplied by the experiment. The decoder only checks consistency with it.

## Rebuilding the papers

A full recent TeX Live installation with pdfLaTeX is sufficient for the supplied vector figures. The shared style is [processes.sty](src/processes.sty). Each manuscript includes its own references. The following command runs the checks and builds all three PDFs into `build/`, leaving the distributed copies in place.

~~~sh
python3 -B verify.py --pdf
~~~

To regenerate the illustrations with [figures.py](src/figures.py), install ReportLab and add `--figures`. All calculations and builds are local.
