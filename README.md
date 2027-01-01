# iMODFIT

iMOD is a versatile toolkit to perform Normal Mode Analysis (NMA) in internal coordinates (IC) on both protein and nucleic acid atomic structures. Vibrational analysis, motion animations and Monte-Carlo simulations can be easily carried out at different scales of resolution using this toolkit. You can also have access to the latest version from our <a href="http://imods.chaconlab.org/">iMODS</a> online server. This repository builds iMODFIT, for flexible fitting into EM maps; iMOD itself is the [IMOD](https://github.com/chaconlab/IMOD) repository.

<table>
     <tr>
        <td><strong>iMODFIT</strong> is an efficient tool for flexible fitting of atomic structures into EM maps based on Normal Mode Analysis in Internal Coordinates. Flexible fitting in internal coordinates with a reduced number of normal modes provides a natural way to alleviate overfitting distortions, such as poor resolution, map defects (e.g., scale inaccuracies, missing densities, resolution anisotropy), or even partial correspondence between the map and the atomic structure.</td>
        <td><a href="https://chaconlab.org/images/sbg/publications/JSB2013cover_YingYang.jpg" target="_blank" rel="noopener noreferrer"><img style="border: 1px solid #000000; margin: 1px; float: right;" title="Click to see a high resolution version of the central image (generated with iMODFIT)" src="https://chaconlab.org/images/publications/JSB2013cover.gif" alt="" width="110" height="150" /></a></td>
     </tr>
</table>

#### References

- López-Blanco JR, Garzón JI, Chacón P. (2011). iMod: multipurpose normal mode analysis in internal coordinates. Bioinformatics. 27 (20): 2843-2850.<a href="http://www.ncbi.nlm.nih.gov/pubmed/21873636"><img src="https://chaconlab.org/images/publications/pubmed.jpg" alt="" align="top" border="0" /></a><a href="https://chaconlab.org/PDF/Bioinformatics2011.pdf"><img src="https://chaconlab.org/images/publications/acrobaticon4.gif" alt="" border="0" /></a>

- López-Blanco JR, Chacón P. (2013). iMODFIT: efficient and robust flexible fitting based on vibrational analysis in internal coordinates (2013).  JSB 184(2):261–270<a href="http://www.sciencedirect.com/science/article/pii/S1047847713002165"><img src="https://chaconlab.org/images/publications/pubmed.jpg" alt="" align="top" border="0" /></a><a href="https://chaconlab.org/PDF/jsb2013.pdf"><img src="https://chaconlab.org/images/publications/acrobaticon4.gif" alt="" border="0" /></a>

iMODFIT has been used by different groups to obtain impressive flexible fittings of:

<sub><sup><sup><sup>
<p>Yeast Golgi AP-3 complex (<a href="https://www.sciencedirect.com/science/article/pii/S0021925821011406" target="_blank" rel="noopener noreferrer">Schoppe et al., J. Biol. Chem. 2021</a>) <br /> Papillomavirus E1 helicase replication fork (<a href="https://www.nature.com/articles/s41467-021-25843-6" target="_blank" rel="noopener noreferrer">Javed et al., Nat. Commun. 2021</a>) <br /> Human Integrin αIIbβ3 receptor (<a href="https://www.pnas.org/content/118/37/e2105004118" target="_blank" rel="noopener noreferrer">Sorrentino et al., PNAS 2021</a>) <br /> Human GluN2A and GluN2B NMDA receptors (<a href="https://www.nature.com/articles/s41467-021-25058-9" target="_blank" rel="noopener noreferrer">Tian et al., Nat. Commun. 2021</a>) <br /> Human Alpha2-macroglobulin (<a href="https://www.sciencedirect.com/science/article/abs/pii/S0141813021012642" target="_blank" rel="noopener noreferrer">Jourdi et al., Int. J. Biol. Macromol. 2021</a>) <br /> Vibrio cholerae DnaB helicase (molecular replacement) (<a href="https://academic.oup.com/nar/article/49/11/6569/6295545" target="_blank" rel="noopener noreferrer">Marsin et al., Nucleic Acids Res. 2021</a>) <br /> Vegetable Hsp21-DXPS complex (<a href="https://www.nature.com/articles/s41467-021-23338-y" target="_blank" rel="noopener noreferrer">Yu et al., Nat. Commun. 2021</a>) <br /> Human PRC2-activating cofactors JARID2 and AEBP2 (<a href="https://science.sciencemag.org/content/371/6527/eabc3393.full" target="_blank" rel="noopener noreferrer">Kasinath et al., Science 2021</a>, see Supplementary) <br /> Porcine Cardiac Actomyosin Complex (<a href="https://doi.org/10.1016/j.str.2020.09.013" target="_blank" rel="noopener noreferrer">Risi et al., Structure 2021</a>)<br /> <br /> Human tyrosine hydroxylase (<a href="https://europepmc.org/article/ppr/ppr214977" target="_blank" rel="noopener noreferrer">Valpuesta et al., Europe PMC 2020</a>)<br /> SARS-CoV-2 Spike prefusion structures (<a href="https://journals.iucr.org/m/issues/2020/06/00/fq5016/index.html" target="_blank" rel="noopener noreferrer">Melero et al., IUCrJ 2020</a>) <br /> Coxsackievirus B-3 virus-like particles (<a href="https://www.mdpi.com/2076-2607/8/9/1287/htm" target="_blank" rel="noopener noreferrer">Hankaniemi et al., Microorganisms 2020</a>) <br /> Chicken Focal Adhesion Kinase (<a href="https://doi.org/10.15252/embj.2020104743" target="_blank" rel="noopener noreferrer">Acebrón et al., EMBO J. 2020</a>) <br /> Asymmetric anthrax lethal toxin (<a href="asymmetric anthrax lethal toxin" target="_blank" rel="noopener noreferrer">Antoni et al., PLoS Pathog. 2020</a>) <br /> Shigella type III needle complex (<a href="https://doi.org/10.1371/journal.ppat.1008263" target="_blank" rel="noopener noreferrer">Lunelli et al., PLoS Pathog. 2020</a>) <br /> Human ID2 complex on DNA (<a href="https://doi.org/10.15252/embr.202050133" target="_blank" rel="noopener noreferrer">Rennie et al., EMBO Rep. 2020</a>)<br />Prokaryotic LdcI–RavA cage-like complex (<a href="https://www.nature.com/articles/s42003-020-0772-0" target="_blank" rel="noopener noreferrer">Jessop et al., Communications Biology 2020</a>)<br /> Murine Perforin-2 (<a href="https://advances.sciencemag.org/content/6/5/eaax8286.full" target="_blank" rel="noopener noreferrer">Ni et al., Science Advances 2020</a>)<br />Human BBSome (<a href="https://elifesciences.org/articles/53910" target="_blank" rel="noopener noreferrer">Klink et al., Elife 2020</a>)<br /> <br /> Capsids from bacteriophage SPP1 (<a href="https://www.nature.com/articles/s41467-019-12790-6" target="_blank" rel="noopener noreferrer">Ignatiou et al., Nat. Commun. 2019</a>)<br /> Lysine decarboxylase (LdcA) from P.aeruginosa   (<a href="https://www.sciencedirect.com/science/article/pii/S0969212619303442" target="_blank" rel="noopener noreferrer">Kandiah et al., Structure 2019</a>)<br />TcA toxins components (<a href="https://advances.sciencemag.org/content/5/10/eaax6497.full" target="_blank" rel="noopener noreferrer">Leidreiter et al., Science Advances 2019</a>)<br />Yeast Remodeling the Structure of Chromatin complex (<a href="https://elifesciences.org/articles/54449" target="_blank" rel="noopener noreferrer">Patel et al., eLife 2019</a>, see Supplementary)<br />Human dynein-2 complex (<a href="https://www.nature.com/articles/s41594-019-0286-y" target="_blank" rel="noopener noreferrer">Toropova et al., Nat. Struct. Mol. Biol. 2019</a>)<br />Human mLST8–CCT complex (<a href="https://www.nature.com/articles/s41467-019-10781-1" target="_blank" rel="noopener noreferrer">Cuéllar et al., Nat. Commun. 2019</a>)<br />Tc holotoxin (<a href="https://www.pnas.org/content/116/46/23083" target="_blank" rel="noopener noreferrer"><span class="highwire-citation-authors"><span class="highwire-citation-author first hw-author-orcid-logo-wrapper" data-delta="0"><span class="nlm-surname">Roderer </span></span></span>et al., PNAS 2019</a>)<br /> Prokaryotic aminopeptidase TET2 (<a href="https://www.nature.com/articles/s41467-019-10490-9" target="_blank" rel="noopener noreferrer">Gauto et al., Nat. Commun. 2019</a>)<br />Prokaryotic potassium channel MloK1 (<a href="https://www.nature.com/articles/s41467-019-09661-5" target="_blank" rel="noopener noreferrer">Righetto et al., Nat. Commun. 2019</a>)<br /> <br /> Murine NMDA receptor (<a href="http://emboj.embopress.org/content/early/2018/11/05/embj.201899894" target="_blank" rel="noopener noreferrer"><span class="highwire-citation-authors"><span class="highwire-citation-author first" data-delta="0"><span class="nlm-surname">Esmenjaud</span></span></span> et al., <span class="highwire-cite-metadata-journal highwire-cite-metadata loaded">EMBO </span>2018</a>)<br /> Human Membrane Attack Complex (<a href="https://www.nature.com/articles/s41467-018-07653-5" target="_blank" rel="noopener noreferrer">Menny et al., Nat. Commun. 2018</a>)<br /> α-Xenorhabdolysin pore-forming toxin (<a href="https://elifesciences.org/articles/38017" target="_blank" rel="noopener noreferrer">Schubert et al., eLife 2018</a>)<br /> Human nicotinic acetylcholine receptor α7 (<a href="http://molpharm.aspetjournals.org/content/93/2/128" target="_blank" rel="noopener noreferrer">Newcombe et al., Mol. Pharmacol. 2018</a>)<br />Human PRC2-dinucleosome (<a href="https://www.nature.com/articles/s41594-018-0023-y" target="_blank" rel="noopener noreferrer">Poepsel et al., Nat. Struct. Mol. Biol. 2018</a>) <br /> Human PRC2 (<a href="http://science.sciencemag.org/content/early/2018/01/17/science.aar5700.full" target="_blank" rel="noopener noreferrer">Kasinath et al., Science 2018</a>) <br /> Human Robo1 ectodomain (<a href="https://www.sciencedirect.com/science/article/pii/S0969212617304021" target="_blank" rel="noopener noreferrer">Aleksandrova et al., Structure 2018</a>) <br /> <br /> AAA+ chaperone ClpC from E.coli (<a href="https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5699869/" target="_blank" rel="noopener noreferrer">Carroni et al., eLife 2017</a>) <br /> NAIP5/NLRC4 murine inflammasome (<a href="http://science.sciencemag.org/content/358/6365/888" target="_blank" rel="noopener noreferrer">Tenthorey et al., Science 2017</a>) <br /> Actin 1 filament from malaria parasite (<a href="http://www.pnas.org/content/114/40/10636.abstract" target="_blank" rel="noopener noreferrer">Pospich et al., PNAS 2017</a>) <br /> Mitotic kinesin MKLP2 (<a href="https://elifesciences.org/articles/27793" target="_blank" rel="noopener noreferrer">Atherton et al., eLife 2017</a>) <br />Hsp100 disaggregase from E.coli (ClpB) (<a href="http://advances.sciencemag.org/content/3/8/e1701726" target="_blank" rel="noopener noreferrer">Deville et al., Science Advances 2017</a>) <br /> Yeast R2TP complex (<a href="http://www.cell.com/structure/abstract/S0969-2126%2817%2930150-8" target="_blank" rel="noopener noreferrer">Rivera-Calzada et al., Structure 2017</a>) <br /> <br /> Human parechovirus 3 (<a href="http://www.nature.com/articles/ncomms11387" target="_blank" rel="noopener noreferrer">Shakeel et al., Nat. Commun. 2016</a>) <br /> TcdA1 toxin (<a href="http://www.nature.com/nsmb/journal/vaop/ncurrent/full/nsmb.3281.html" target="_blank" rel="noopener noreferrer">Gatsogiannis et al., Nat. Struct. Mol. Biol 2016</a>)<br /> Yeast RNA polymerase I (<a href="http://www.nature.com/ncomms/2016/160715/ncomms12126/full/ncomms12126.html" target="_blank" rel="noopener noreferrer">Pilsl et al., Nat. Commun. 2016</a>)<br />PRC1-microtubule complex (<a href="http://www.pnas.org/content/113/34/9430.full" target="_blank" rel="noopener noreferrer">Kellogg et al., PNAS 2016</a>)<br />Human p53/RNA polymerase II complex (<a href="http://genesdev.cshlp.org/content/30/22/2527.full" target="_blank" rel="noopener noreferrer">Singh et al., Genes &amp; Dev. 2016</a>)<br />Human cytoplasmic actomyosin complex (<a href="http://www.nature.com/nature/journal/vaop/ncurrent/full/nature18295.html" target="_blank" rel="noopener noreferrer">Von der Ecken et al., Nature 2016</a>)<br /> Human TFIID (<a href="http://www.nature.com/nature/journal/v531/n7596/full/nature17394.html" target="_blank" rel="noopener noreferrer">Lauder et al., Nature 2016</a>) <br /> RavA ATPase (<a href="http://www.ncbi.nlm.nih.gov/pmc/articles/PMC4832331/" target="_blank" rel="noopener noreferrer">Kandiah et al., Sci Rep. 2016</a>) <br /> <br /> DnaK<sub>NBD</sub>-GrpE complex (<a href="http://www.jbc.org/content/290/16/10083.full" target="_blank" rel="noopener noreferrer"> Melero et al., JBC. 2015</a>) <br /> Human parechovirus 1 (<a href="http://jvi.asm.org/content/89/18/9571.full" target="_blank" rel="noopener noreferrer">Shakeel et al., J. Virol. 2015</a>) <br /> <br /> Mature HIV-1 capsid (<a href="http://www.ncbi.nlm.nih.gov/pmc/articles/PMC3729984/" target="_blank" rel="noopener noreferrer">Zhao et al., Nature. 2013</a>, see Supplementary)<br />Human coxsackievirus (enterovirus) (<span id="bb0230"><a id="ancbb0230" class="intra_ref" href="http://jvi.asm.org/content/87/7/3943.full" target="_blank" rel="noopener noreferrer">Shakeel et al., J. Virol. 2013</a></span>) <br /> <br /> ATP synthase from T.thermophilus (<span id="bb0130"><a id="ancbb0130" class="intra_ref" href="http://www.nature.com/nature/journal/v481/n7380/full/nature10699.html" target="_blank" rel="noopener noreferrer">Lau and Rubinstein, Nature 2012</a></span>) <br /> Yeast vacuolar ATPase (<span id="bb0185"><a id="ancbb0185" class="intra_ref" href="https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3496068/" target="_blank" rel="noopener noreferrer">Oot et al., Structure 2012</a></span>)</p>
</sup></sub></sub></sub>

This repository builds iMODFIT, which is iMOD plus fitting into a volume:

- **imodfit** fits an atomic structure into an EM density map. Its source is `apps/nmafit/nmafit.cpp` of [chaconlib](https://github.com/chaconlab/chaconlib), built here with `-DFITTING` (without it, the same source is iMORPH, which the [IMOD](https://github.com/chaconlab/IMOD) repository builds). See the <a href="#iMODFIT_guide">iMODFIT user guide</a>.
- **pdb2vol** converts PDB models into maps and **rmsd** compares structures (chaconlib's `apps/pdb2vol` and `apps/rmsd`); **voltool** (chaconlib's `apps/voltool`) processes maps.
- **montool** (`src/montool`, optional, `-DIMOD_BUILD_EXTRA_TOOLS=ON`) relates a PDB model to a map target; it comes from the old sbg tree, which had no build configuration for it.

The libraries (`libnma`, `libnmafit`, `libvolume`, `libpdb`, `libtools`) and the command-line parser (`chacon::cli`) come from [chaconlab/chaconlib](https://github.com/chaconlab/chaconlib). CMake fetches it at configure time, pinned to a commit (`IMOD_CHACONLIB_TAG`); `-DFETCHCONTENT_SOURCE_DIR_CHACONLIB=<dir>` uses a local checkout instead.

iMOD, iMORPH and ilmode are documented and built in the IMOD repository. Step-by-step examples are in [TUTORIAL.md](TUTORIAL.md); its iMOD and iMORPH parts apply to the IMOD repository.

## Quick start

```bash
git clone https://github.com/chaconlab/IMODFIT.git
cd IMODFIT
cmake -S . -B build
cmake --build build -j
```

The default GCC flavor builds `imodfit_gcc`, `pdb2vol_gcc`, `voltool_gcc` and `rmsd_gcc` into
`bin/`, and the static libraries into `build/lib`. `bin/` is tracked and holds the shipped
binaries (`*_gcc`: GCC with reference BLAS/LAPACK; `imodfit_mkl` and the unsuffixed `rmsd`:
Intel oneAPI icpx with MKL), and there is no `IMOD_BIN_DIR` to redirect the output: a build
overwrites them, so run a verification build from a copy of the repository if they must stay
untouched.

```bash
bin/imodfit_gcc imodfit_test/1sx4A.pdb imodfit_test/1oel.ccp4 10 0 -i 200 --filter 1 -o check
```

It writes `check_fitted.pdb`, `check_score.txt` and `check.log` in the working directory.

chaconlib is fetched at configure time, so the first configure needs network. An existing
checkout can be used with `-DFETCHCONTENT_SOURCE_DIR_CHACONLIB=<path>`.

## Requirements

| Dependency | Needed for | Notes |
|---|---|---|
| CMake 3.16+ | configure | `cmake_minimum_required(VERSION 3.16)` |
| C++ compiler | every tool | g++ by default (the shipped binaries come from GCC 13); icpx with `IMOD_INTEL=ON` |
| chaconlib | every tool | fetched by CMake `FetchContent` at `IMOD_CHACONLIB_TAG`; `-DFETCHCONTENT_SOURCE_DIR_CHACONLIB=<dir>` uses a local checkout |
| ARPACK (`libarpack`) | `imodfit`, `montool` | `find_library(IMOD_ARPACK_LIB NAMES arpack)`; configure stops with a message if missing. `-DCMAKE_PREFIX_PATH=<prefix>` or `-DIMOD_ARPACK_LIB=<path>` |
| LAPACK and BLAS | `imodfit`, `montool` | `IMOD_LAPACK_LIB` and `IMOD_BLAS_LIB` first, then `find_package(LAPACK)`; the Intel flavor takes them from MKL through `-qmkl` |
| gfortran runtime | `imodfit`, `montool` | linked by name, as in the old makefiles |
| FFTW3 single precision (`libfftw3f`, `fftw3.h`) | `imodfit`, `pdb2vol`, `voltool`, `montool` | `IMOD_FFTW3F_LIB` and `IMOD_FFTW_INCLUDE_DIR`; in the Intel flavor `fftw3.h` is looked up under `$MKLROOT` |

`rmsd` and `pdbtool` link only `libpdb` and `libtools`, but ARPACK, LAPACK and BLAS are still
required at configure time because `imodfit` needs them.

## Build options

| Option | Default | Effect |
|---|---|---|
| `IMOD_INTEL` | `OFF` | Intel oneAPI icpx + MKL instead of g++ + reference LAPACK/BLAS; the executables drop the `_gcc` suffix (`imodfit_mkl`, `pdb2vol`, `rmsd`) |
| `IMOD_BUILD_EXTRA_TOOLS` | `OFF` | additionally build `pdbtool_gcc` (GCC) / `pdb` (Intel) and `montool_gcc` (GCC only); the default build produces exactly the binaries the old scripts did |
| `IMOD_USE_ENV_FLAGS` | `OFF` | honour `CXXFLAGS`, `CFLAGS`, `CPPFLAGS` and `LDFLAGS` from the environment; off by default, and cleared before `project()`, so an active conda environment cannot silently change the numbers |
| `IMOD_CHACONLIB_TAG` | `f0ca4f4` | chaconlib commit fetched by `FetchContent` |
| `IMOD_ARPACK_LIB`, `IMOD_LAPACK_LIB`, `IMOD_BLAS_LIB`, `IMOD_FFTW3F_LIB`, `IMOD_FFTW_INCLUDE_DIR` | autodetected | point CMake at one dependency directly |

## Other flavors

Intel oneAPI (icpx + MKL):

```bash
cmake -S . -B build-intel -DIMOD_INTEL=ON
cmake --build build-intel -j
```

Needs `icpx` and MKL in the environment (`source /opt/intel/oneapi/setvars.sh`) and
`-DCMAKE_PREFIX_PATH=<prefix with ARPACK and fftw3.h>`; the conda oneAPI packages have no
`fftw3.h`. Tested on 2026-12-23 with icpx 2026.2.1 and MKL 2026.2.2: every tool builds, and
against g++ `imodfit` gives the same correlations on the golden cases (0.7893 with `--filter 1`,
0.7936 with `--filter 2`) with fitted coordinates agreeing to 0.002 A. The golden hashes are for
g++ only. The shipped Intel binaries (rebuilt 2026-12-30) need GLIBC 2.38 and, except `rmsd`,
the MKL 2026 libraries (`libmkl_*.so.3`).

Optional extra tools (pdbtool and montool):

```bash
cmake -S . -B build -DIMOD_BUILD_EXTRA_TOOLS=ON
cmake --build build -j
```

The same builds through the wrapper scripts; extra arguments are forwarded to the configure
step, and with no flavor they build every one whose toolchain is found:

```bash
./compile.sh gcc          # every tool, GCC flavor
./compile.sh intel        # every tool, Intel oneAPI flavor
./compile.sh              # every flavor whose toolchain is available
./compile.sh gcc -DCMAKE_PREFIX_PATH=/path/to/prefix
./compile_imodfit.sh gcc  # the same build through target imodfit_all
```

## Tests

```bash
ctest --test-dir build
```

or run the golden harness directly:

```bash
tests/golden/check.sh
```

It runs `imodfit` on `imodfit_test/1sx4A.pdb` into `imodfit_test/1oel.ccp4` once per filtration
method (`--filter 1`, `--filter 2`, seed 7) and compares the 10 outputs against
`tests/golden/expected.sha256`; wall-clock timings and absolute paths are normalised before
hashing. The harness reads the binaries from `bin/`, so build before running it. The iMOD,
iMORPH and `nmacm` cases moved with their tools to the IMOD and NMA repositories. Migration
note: the reported count is not self-policing, because the case list is derived from the outputs
actually produced, so a suite producing zero files would silently shrink it; a future hardening
step would assert the produced manifest size against `expected.sha256`. See
[tests/golden/README.md](tests/golden/README.md).

<a name="iMODFIT_guide"></a>
## iMODFIT user guide

For flexible fitting of a single atomic structure into an EM density map enter the following command at the prompt.
``` 
 >imodfit <pdb> <map> <resolution> <cutoff>
```
<p>where:</p>
<table class="text" style="width: 550px;" border="2" cellspacing="4" cellpadding="2">
<tbody>
<tr>
<td bgcolor="#F0F0F0 ">pdb</td>
<td>PDB initial model (required).</td>
</tr>
<tr>
<td bgcolor="#F0F0F0 ">map</td>
<td>Target EM map file (required). Situs and CCP4 formats are accepted, but extensions ".sit" and ".cpp4" are mandatory.</td>
</tr>
<tr>
<td bgcolor="#F0F0F0 ">resolution</td>
<td>Resolution (required). Our resolution criterion follows EMAN package procedures (e.g. PDB2MRC tool)</td>
</tr>
<tr>
<td bgcolor="#F0F0F0 ">Cutoff</td>
<td>EM map threshold (required). All density levels below this value will not be considered.</td>
</tr>
</tbody>
</table>
<p>iMODFIT outputs the following files: </p>
<ul>
<li><i>imodfit_fitted.pdb --&gt; fitted  atomic structure</i></li>
<li><i>imodfit_score.txt </i>--&gt; score file to check for convergence</li>
<li><i>imodfit.log</i>--&gt; used command log</li>
</ul>
<p> The more common options to customize your fitting are:</p>
<table class="text" style="width: 550px;" border="2" cellspacing="4" cellpadding="2">
<tbody>
<tr>
<td bgcolor="#F0F0F0 " width="80">−h</td>
<td>Displays usage information and exits</td>
</tr>
<tr>
<td bgcolor="#F0F0F0 ">−i &lt;int&gt;</td>
<td>Maximum number of iterations (default=10000).</td>
</tr>
<tr>
<td bgcolor="#F0F0F0 ">−m</td>
<td>Coarse-Grained model: 0=CA, 1=3BB2R, 2=Full-Atom, 3=NCAC(experimental) (default=2).</td>
</tr>
<tr>
<td bgcolor="#F0F0F0 ">−x</td>
<td>Considers first CHI dihedral angle (default=disabled).</td>
</tr>
<tr>
<td bgcolor="#F0F0F0 ">−t</td>
<td>Outputs a Multi-PDB trajectory movie (&lt;basename_movie&gt;.pdb)</td>
</tr>
<tr>
<td bgcolor="#F0F0F0 ">−n &lt;int/float&gt;</td>
<td>Used modes range, either number [1,N] &lt;integer&gt;, or ratio [0,1) &lt;float&gt; (default=0.2).</td>
</tr>
<tr>
<td bgcolor="#F0F0F0 ">−e &lt;int/float&gt;</td>
<td>Excited modes range, either number [1,nevs] &lt;integer&gt;, or ratio [0,1) &lt;float&gt; (default=0.02)</td>
</tr>
<tr>
<td bgcolor="#F0F0F0 ">−F</td>
<td>Enables full-atom output models.</td>
</tr>
<tr>
<td bgcolor="#F0F0F0 ">−o &lt;string&gt;</td>
<td>Output files basename (default=imodfit).</td>
</tr>
<tr>
<td bgcolor="#F0F0F0 ">−P &lt;int&gt;</td>
<td>Pairwise interaction potential: (default=0)<br />    0=inverse exponential (= k/(1+(x/x0)^p), if x &lt; c, else k=0)<br />    1=cutoff (= k, if x &lt; c, else k=0)<br />    2=Topology &amp; Secondary Structure (--func is mandatory)<br />By default an extra torsional potential will be added.</td>
</tr>
<tr>
<td bgcolor="#F0F0F0 ">−f &lt;string&gt;</td>
<td>ASCII file defining the ICs to be fixed with the format:<br />    Protein:       "index phi chi psi"<br />    NAcid:         "index alpha beta gamma chi epsilon zeta"<br />    Inter-chain:   "index IC"<br />Where IC-name= 0(fixed) or 1(mobile)<br />A demo file can be generated using iMODE with the --save_fixfile option.</td>
</tr>
<tr>
<td bgcolor="#F0F0F0 ">−r &lt;float&gt;</td>
<td>Randomly fixed ratio of Dihedral Coords. Example: 0.7 = 70% of dihedrals will be randomly fixed. (Rotational/Translational coords. always mobile)</td>
</tr>
<tr>
<td bgcolor="#F0F0F0 ">−S</td>
<td>All dihedral coordinates belonging to residues matching the indicated SS identifiers will be fixed. Ex: "HE" will fix the dihedrals corresponding to alpha-helices and beta-sheets.</td>
</tr>
</tbody>
</table>
