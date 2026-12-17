k18geant4
=========

K1.8 geant4 simulation tool.

## Platform

This tool is developed on the platform of KEKCC, Red Hat Enterprise Linux release 9.3 (Plow).
- g++ (GCC) 11.4.1
- ROOT 6.32.04
- Geant4 11.2.2

## Anaconda setting

To use Python,
it is necessary to build the Anaconda local environment once using the `conda` command as follows.
Note that it is recommended to use `conda install` instead of `pip install` in the anaconda environment.

```sh
$ conda create -n myenv python=3.9 # myenv is an example name
$ conda activate myenv
$ conda install numpy psutil pyyaml rich
```

Add the following line in .bashrc to activate your environment.

```sh
conda activate myenv
```

If the prompt header of conda is annoying, add the following line in .condarc.

```yaml
changeps1: False
```

## How to install

Set environment variables.

```shell
. /sw/packages/root/6.32.04/bin/thisroot.sh
. /sw/packages/geant4/11.2.2/bin/geant4.sh
. /sw/packages/geant4/11.2.2/share/Geant4/geant4make/geant4make.sh
conda activate myenv
export G4WORKDIR=$HOME/work/geant4 # set as you like
export PATH=/group/had/sks/software/unpacker/e70/bin:$PATH
export PATH=$G4WORKDIR/bin/Linux-g++:$PATH
```

then

```shell
git clone git@github.com:jparc-k18/k18-geant4.git k18geant4
cd k18geant4
git checkout k18dev
./build.sh
```



## How to use

Arguments of ConfFile and OutputName are necessary.
G4Macro is an optional argument.

```shell
./bin/G4S2S [ConfFile] [OutputName] (G4Macro)
./bin/G4S2S param/conf/default.conf foo.root
./bin/G4S2S param/conf/default.conf foo.root bar.mac
```

### K18 upstream beam-through

Use `Generator: 6380` for a K18 beam-through sample.  The generator samples
the target-plane phase space, back-propagates it through the K18 field to find
an upstream starting state, and then transports the particle forward once in
Geant4.  `Generator: 6381` adds the configured missing-mass reaction when the
transported beam reaches the sampled target vertex.

The phase-space source may be an idealized Gaussian configuration or a measured
`BcOutTracking` ROOT file.  A calibrated `BcOutTracking` file can be used
directly; no `.dat` conversion is required:

```text
Generator:                    6380
UseK18Beamline:               1
K18PhaseSpaceParticle:        kaon+
K18PhaseSpaceP:               1.4
K18PhaseSpaceProfile:         /path/to/run74894_BcOutTracking.root
K18PhaseSpaceProfileTree:     bcout
K18PhaseSpaceProfileP:        1.4
K18PhaseSpaceProfileTargetZ:  1503.0
K18PhaseSpaceProfileChiSqMax: 5.0
K18PhaseSpaceProfileMaxTracks: 200000
```

For direct `bcout` input, the loader requires `ntrack == 1` and
`chisqr < K18PhaseSpaceProfileChiSqMax`, then evaluates
`x=x0+u0*z` and `y=y0+v0*z` at the configured target-plane `z`.  One raw
`BcOutTracking` ROOT file supplies one charge/momentum anchor; use a separate
configuration or file for each momentum point.  The particle charge selects
the charge sign and `K18PhaseSpaceProfileP` labels the anchor momentum.

A `K18Tracking` ROOT file (tree `k18track`) can be used the same way when
the momentum should come from the measured track as well:

```text
K18PhaseSpaceProfile:            /path/to/run74894_K18Tracking.root
K18PhaseSpaceProfileTree:        k18track
K18PhaseSpaceUseProfileMomentum: 1
```

The loader requires `ntK18 == 1` and `chisqrK18 < K18PhaseSpaceProfileChiSqMax`,
evaluates the BcOut side of the K18 track (`xout`, `yout`, `uout`, `vout`, the
same z=0 convention as `bcout`) at the target-plane `z`, and stores `p_3rd`
with each track.  With `K18PhaseSpaceUseProfileMomentum: 1` the beam momentum
is taken from the same track as x/y/u/v, so the measured correlation is kept
and `K18PhaseSpaceDPOverP` is not used.  `K18PhaseSpaceProfileP` still labels
the anchor and must match `K18PhaseSpaceP`.  When the tree name is omitted,
`k18profile`, `k18track` and `bcout` are tried in that order.

The existing ASCII moments format and the empirical ROOT format with a
`k18profile` tree remain supported.  See `README_UPSTREAM.md` for the full
configuration reference and the `6381` reaction overrides.

Minimal configurations are provided in `param/conf/`:

- `k18_6380_gaussian_example.conf`: generator 6380 without an external profile;
- `k18_6380_bcout_example.conf`: generator 6380 with direct `bcout` input;
- `k18_6381_bcout_reaction_example.conf`: generator 6381 with direct `bcout`
  input and an illustrative two-body reaction;
- `k18_6380_k18track_example.conf`: generator 6380 with direct `k18track`
  input, momentum included;
- `k18_6381_k18track_reaction_example.conf`: generator 6381 with direct
  `k18track` input, momentum included;
- `k18_6381_e90_cusp_example.conf`: E90
  `d(K-,pi-)Sigma-N` cusp at 1.4 GeV/c;
- `k18_6381_e75_phase1_li7_example.conf`: E75 phase-1
  `7Li(K-,K+)7_XiH` at 1.8 GeV/c;
- `k18_6381_kpi_c12lambda_example.conf`: `12C(K-,pi-)12_LambdaC`;
- `k18_6381_kk_c12xibe_example.conf`: `12C(K-,K+)12_XiBe`;
- `k18_6381_pik_c12lambda_example.conf`: `12C(pi+,K+)12_LambdaC`.

For the four direct-input examples, replace the `/path/to/...BcOutTracking.root`
or `/path/to/...K18Tracking.root` entry with one calibrated ROOT file.  No converted `.dat` file is needed.
The five reaction examples contain only repository-relative Geant4 paths and
can be launched directly from the repository root.  Their matching K18 and
S-2S analyzer configurations are under
`k18-analyzer/runmanager/runlist/k18_6381_*_{k18,s2s}.conf`.

### Beamline & Detector Geometry Specification

The physical K1.8 beamline and detector elements are **fixed to nominal experimental design values** to ensure realistic simulation without unnecessary configuration complexity:
- **Continuous beam pipe** is always constructed (`K18BeamPipe` toggle is deprecated).
  The Q10–Q11 and Q12–Q13 star ducts (QRE-G031/G032) use 8 mm Al walls
  (A6063-T6 approximation); the outer/inner tips are 147.17/139.17 mm from the axis.
  The D4 duct (ORE-G35) has 6 mm walls around a 348 × 138 mm vacuum aperture.
  The model retains straight tangent sections and an R4000 bend, not the short
  upstream chord. SUS316L approximates both SUS304 walls and mixed joint rings
  (34 mm thick, radii 185–220 mm; Q11/Q12 near-face gaps 62/85 mm).
  Regenerate beam samples for comparisons: the old wall-free aperture is different.
- **Vacuum windows** (SUS316L, 0.1 mm thickness, 100 mm radius) are always placed at the vacuum-duct ends,
  85 mm outside the Q10 upstream and Q13 downstream endguard faces (measured 2026-12-07), i.e. VI+85 mm and VO-85 mm.
  VI/VO themselves (the transport-matrix planes) are unchanged; air fills the 85 mm between each window and VI/VO.
- **BFT scintillation fibers** (polystyrene, 1.0 mm diameter) and light-shielding black sheet (0.15 mm) are always active.
- **BC3/BC4 realistic chamber films** (Mylar windows, cathode foils, Al/carbon evaporated coatings) are always active.
- **BH2 trigger counter** is always present.

Obsolete toggle keys (`K18BeamPipe`, `K18VacuumWindows`, `K18BFTRealisticMaterial`, `K18BcOutFilms`, etc.) in older configuration files will emit a warning and use these nominal experimental defaults.
