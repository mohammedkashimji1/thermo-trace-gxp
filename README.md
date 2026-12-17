# ThermoTrace GxP

[**Open the live demo ↗**](https://mohammedkashimji1.github.io/projects/thermo-trace-gxp/) · [All project demos](https://mohammedkashimji1.github.io/projects/)

Try the door-ajar scenario and change the thermal buffer. The simulation is for education only and cannot determine whether a product is safe to use.

Created by [Mohammed Kashimji](https://github.com/mohammedkashimji1)

ThermoTrace GxP explores how a temperature excursion affects a cold-chain model. It compares readings from an air logger with a simulated vial temperature, then summarizes mean kinetic temperature (MKT) and modeled vaccine vial monitor (VVM) exposure.

## Try the refrigerator example

Use Python 3 from the repository root. The command line uses only the standard library and was tested with Python 3.12. On Windows, you can use `py` in place of `python3`.

```bash
python3 cli.py --csv sample_data/clinic_door_ajar.csv --product pentavalent_vvm14 --tau 39.71
```

The [sample log](sample_data/clinic_door_ajar.csv) contains 19 readings over 48 hours. With these settings, the program reports a peak air temperature of 13.80 °C and a modeled peak vial temperature of 13.73 °C. Run the example again with `--tau 0` to see how the thermal buffer affects the result.

| Option | Purpose |
| --- | --- |
| `--csv` | Read two columns in chronological order, elapsed hours followed by temperature in °C. |
| `--product` | Select a profile from the [product catalog](thermoguard_engine/kinetics.py). Use `python3 cli.py --help` to list the choices. |
| `--tau` | Set the thermal time constant in minutes. |
| `--prior-vvm` | Set the percentage of VVM life already consumed in the simulation. |
| `--json` | Print the complete calculation as JSON. |

## Open the browser workbench

```bash
python3 cli.py --serve --port 8080
```

Open [ThermoTrace GxP](http://127.0.0.1:8080/thermoguard_gxp.html). The [web interface](thermoguard_gxp.html) loads Chart.js 4.4.1 and Tailwind CSS 3.4.17, both MIT-licensed, plus Google Fonts. These assets require an internet connection. The Python calculations work offline. Press Ctrl+C to stop the server.

## Check the implementation

```bash
python3 -m unittest discover -s tests -v
```

The [10 tests](tests/test_kinetics.py) cover temperature conversion, time-weighted MKT, VVM models, thermal lag, excursion flags, input validation and reproducible hashing.

## Model references

The [calculation engine](thermoguard_engine/kinetics.py) documents its inputs and assumptions. The project references include the following sources.

- [USP General Chapter 1079.2](https://www.usp.org/sites/default/files/usp/document/supply-chain/apec-toolkit/USP%20GC1079.2.pdf) for mean kinetic temperature.
- [Goldwood and Diesburg](https://pmc.ncbi.nlm.nih.gov/articles/PMC5736983/) for vaccine vial monitor modeling.
- [Thermal buffer study](https://dataloggerinc.com/resource-article/thermal-buffer-effective/) for time constants.
- [Controlled temperature chain review](https://pmc.ncbi.nlm.nih.gov/articles/PMC7915947/) and [Kartoglu et al.](https://www.tandfonline.com/doi/full/10.1586/14760584.2014.923761) for exposure scenarios.

## Scope and license

This educational prototype has not been validated for regulatory compliance or product release decisions. Treat its results as simulation output.

Released under the MIT License.
