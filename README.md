# Is dark energy changing? A scalar field tested against real data

A learning project in cosmology. It asks whether dark energy is constant or slowly losing strength, and tests the idea against public data from galaxies and supernovae.

![Strength of dark energy over time: constant at 100%, or falling to 90.5% today according to the best fit](figures/weakening.png)

**The answer so far: maybe, but the evidence is weak.** A dark energy field that rolls down an exponential slope fits the data slightly better than a cosmological constant. The signal is about 2 sigma, and chance alone produces one like it 1 time in 30. The standard explanation still stands.

**[Read the full study](STUDY.md)** ([PDF](study.pdf), [PDF in Portuguese](Dark-energy-study-portuguese-version.pdf)). It starts with a section without equations.

## Before you rely on this

- **This is an amateur study** by Renato Moura Cavalcanti da Silva, not peer-reviewed research.
- **The model is not new.** The same exponential slope was tested by [Akrami, Alestas and Nesseris (2025)](https://arxiv.org/abs/2504.04226).
- **It was developed with an AI assistant** (Claude, by Anthropic), which derived the model, wrote the code and drafted the text at my request. I use it to learn.
- **Corrections are welcome.** If you find a mistake, please open an issue.

## What is here

| File | What it is |
| --- | --- |
| [`STUDY.md`](STUDY.md), [`study.pdf`](study.pdf) | the full study: theory, calculations, data, results and conclusion |
| [`dark_energy.py`](dark_energy.py) | downloads the data, fits the models and draws the charts |
| [`make_figures.py`](make_figures.py) | draws the three illustrated figures |
| [`results/`](results) | tables, charts, the MCMC chain and the simulated universes |
| [`figures/`](figures) | the illustrated figures |

## How to run it

You need Python 3.10 or newer.

```
pip install -r requirements.txt
python dark_energy.py --quick
```

The first run downloads about 40 MB of public data into a folder called `data`. The table of results appears in about a minute.

| Command | What it does | Time on 2 cores |
| --- | --- | --- |
| `python dark_energy.py --quick` | table of results | 30 seconds |
| `python dark_energy.py --check` | repeats calculations already published by DESI | 15 seconds |
| `python dark_energy.py` | adds the uncertainty of λ and the charts | 4 minutes |
| `python dark_energy.py --all` | does the same for every supernova catalog | 15 minutes |
| `python dark_energy.py --simulate 200` | creates fake universes and measures the strength of chance | 10 minutes |
| `python make_figures.py` | redraws the illustrated figures | 1 minute |

To test another shape for the slope, edit the function `slope` in `dark_energy.py`.

## Can you trust the code?

The command `--check` compares this program with table VI of the [DESI DR2 paper](https://arxiv.org/abs/2503.14738). The numbers are the chi-square improvement of the w0–wa curve over a cosmological constant:

| Data | Published | This program |
| --- | --- | --- |
| DESI | −4.7 | −4.66 |
| DESI + compressed CMB | −8.0 | −8.01 |
| DESI + Pantheon+ | −4.9 | −4.90 |
| DESI + Union3 | −10.1 | −10.06 |

## Data and credits

The data belong to the teams that measured them. They are not copied into this repository: the program downloads them from the original sources. If you use them, cite the original papers.

| Data | Files | Paper |
| --- | --- | --- |
| DESI DR2 | [CobayaSampler/bao_data](https://github.com/CobayaSampler/bao_data) | [arXiv:2503.14738](https://arxiv.org/abs/2503.14738) |
| DES-Dovekie | [CobayaSampler/sn_data](https://github.com/CobayaSampler/sn_data) | [arXiv:2511.07517](https://arxiv.org/abs/2511.07517) |
| Pantheon+ | [PantheonPlusSH0ES/DataRelease](https://github.com/PantheonPlusSH0ES/DataRelease) | [arXiv:2202.04077](https://arxiv.org/abs/2202.04077) |
| Union3 | [CobayaSampler/sn_data](https://github.com/CobayaSampler/sn_data) | [arXiv:2311.12098](https://arxiv.org/abs/2311.12098) |

The sound ruler was calibrated with [CAMB](https://github.com/cmbant/CAMB).

## License

The code is under the [MIT License](LICENSE). The text and figures are under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
