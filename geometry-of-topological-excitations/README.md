# Geometry of Topological Excitations

**Ningyi Li** · Three research preprints and a supplement

What can a laboratory infer from the geometry of the region in which it operates? These papers start with time composition, disjoint placement and the possibility of repeating an experiment in a larger region. A disk tests the mobility of an excitation. An annulus tests its winding. A disconnected region tests whether a charge can pass between components.

| Paper | Read | Source | Main question |
| --- | --- | --- | --- |
| I | [Local Processes, Braiding, and Planar Excision](01-geometric-axioms.pdf) | [LaTeX](src/01-geometric-axioms.tex) | When do disk experiments generate all planar operations? |
| II | [Local Responses of Supported Gapped Loops in the Toric Code](02-supported-loops.pdf) | [LaTeX](src/02-supported-loops.tex) | Which local actions can a gapped loop leave behind? |
| III | [Transparent Charges, Regional Operations, and the Defect of Gluing](03-transparent-charges.pdf) | [LaTeX](src/03-transparent-charges.tex) | How many regional systems share one pointed disk theory? |
| Supplement to III | [When an Annulus Enables Charge Transfer](supplement-iii/nested-transfer.pdf) | [Source and checks](supplement-iii/) | Can a gapped local model distinguish two disks from a disk surrounded by a ring? |

## Results and reading guide

**I.** Section 2 lists the assumptions and separates the optional invertibility and winding tests. Disk enlargement produces coherent motion. Positivity, finite generation and separation by exterior vacuum matrix elements give duals. Independent simple windings let one construct charge projectors and prove the comparison with ribbon diagrams. Section 5 constructs the vacuum decomposition inside a disk. Section 6 builds the collar actions from inclusions before applying the geometric skein gluing theorem. This gives excision for the additive, idempotent-complete linear balanced product. Section 7 gives a finite test for deciding whether a table of phases on an embedded graph comes from local endpoint operations in one disk theory.

**II.** The main theorem classifies projective spectral-flow actions on states clean in a collar of a proper subsurface $R$ of the torus. This retains probes outside the tested region. With convergent crossing readings in a fixed calibration the group is

$$
\mathcal G(R)\simeq H_1(R;\mathbb Z_2\oplus\mathbb Z_2).
$$

Section 5 distinguishes weakly perturbed base points from loops confined to a convex gapped neighborhood. For a general admissibly connected endpoint the construction of all labels allows range $O(L^\delta)$ for any fixed $0<\delta<1$. Equality of actions is independent of the preparation path. Charge names across lattice sizes require a calibration. The appendices recover the finite point processes from local vacuum tests and give an exactly gapped counterexample to a strict reduced-support rule. The classification concerns the image of the response map. Injectivity on homotopy classes is open here.

**III.** Here $R$ denotes the radical of the full winding pairing on a finite charge group $A$. At fixed marked disk data, the regional operations in the stated uniform planar setting are classified by

$$
T_{\mathrm{s}}\le T_{\mathrm{n}}\le K\le R.
$$

The first two groups govern separated and nested charge transfers. The third is invisible to every allowed annular probe. For a disk with $h$ holes cut into two disks, the comparison on blank endomorphisms has

$$
(\dim\mathrm{source},\ \mathrm{rank},\ \dim\mathrm{target})
=\bigl(|A/T_{\mathrm{s}}|^h,\ |A/R|^h,\ |A/K|^h\bigr).
$$

Section 6 also describes the comparison on simple objects. At each total charge it is pullback along the winding map from $(A/K)^h$ to the character group of $(A/T_{\mathrm{s}})^h$. A simple channel can disappear or split. The first two rows of the binary example have identical cut data and different nested transfers. The hypotheses keep the plane and its point at infinity fixed.

**Supplement to III.** A constrained spin model has $T_{\mathrm{s}}=0<T_{\mathrm{n}}=\mathbb Z_2$ with exact support tested after generation of the control algebra. A small exchange perturbation can erase the distinction while preserving the ground vector and gap. On surfaces a local circuit test forces the binary turn rules to represent a spin structure. Counts of simple objects on disconnected regions determine its class. The [supplement has its own two verification scripts](supplement-iii/#reproduce-the-checks).

**A short route through the examples.** Start with the four-by-four winding table in Paper I, Section 8. Next read the crossing estimate in Paper II, Section 3. Then compare the four rows for a symmetric binary charge in Paper III, Section 7. Two choices of allowed experiments in the same toric code give different rows. Counting regional systems therefore differs from counting Hamiltonian phases.

## Reproducing the examples

Run from this directory using Python 3.9 or newer with NumPy installed. No network access is needed for the calculations.

~~~sh
python3 -B verify.py
~~~

| Check | What it tests |
| --- | --- |
| [Disk experiments](checks/check_disks.py) | All 128 neutral inputs and 49 ordered instruction pairs of the two junctions, the triangle obstruction, and small projector identities |
| [Crossing labels](checks/check_response.py) | Primal and dual intersections, common stabilizer reductions on the clean and crossing sectors of a collared annulus, filling, a punctured torus and the electric-magnetic permutation |
| [Readout calculator](checks/probes.py) | Fourier inversion, 341 synthetic crossing records and rejection of an incompatible phase |
| [Weak-field example](checks/check_chain.py) | Row symmetries, the half-chain support calculation, small spectra and reflection matrices, with a higher-precision check of small pivots |
| [Regional classification](checks/check_flags.py) | Flag orbits, 3,366 labeled forests, and ranks and primitive-idempotent images for 114 gluing maps over a finite field containing the required roots of unity |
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
