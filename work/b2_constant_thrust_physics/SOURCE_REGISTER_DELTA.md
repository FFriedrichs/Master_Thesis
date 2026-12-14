# Quellenregister · Ergänzung 6.1

Stand 13.12.2026. Kapitel sind Zielkapitel der Arbeit. Fundstellen bei HTML ohne Seitenzählung bezeichnen die jeweilige Überschrift bzw. die abgedruckte Gleichung. Codezeilen beziehen sich ausschließlich auf die festgeschriebene Version.

## Grundlagen der Turbomaschinen

RWTH Aachen, *Grundlagen der Turbomaschinen*, Skriptum_GTM.pdf, WS 2024/25, 290 PDF-Seiten. Sekundärnachweis über den [Originalabgleich im Projekt, Abschnitt 4](https://github.com/FFriedrichs/Master_Thesis/blob/84cd5a9ce54698a9eacc8f40095e75d9427a8e1f/PROJECT_CONTEXT.md#4-physikalischer-bezug-aus-grundlagen-der-turbomaschinen) und [G01–G06](../../MATHEMATICAL_FORMULA_CATALOG.md). Das Skript lag in diesem Checkout nicht selbst vor. Kein öffentlicher DOI oder Direktlink im Abgleich. Keine zusätzlichen GTM-Seiten aus Vermutung zugeordnet.

| Beleg | Original | Zielkapitel und Nutzung |
|---|---|---|
| G01/02 | (4.1) S. 62, (5.34) S. 81 | Grundlagen · Verdichterarbeit, stationäre Energiebilanz |
| G03 | (5.133)–(5.134) S. 101 | Grundlagen · Euler-Arbeit, vernachlässigbare Gehäusereibarbeit |
| G04 | (7.17) S. 127, (7.20) S. 128, (7.26) S. 129 | Grundlagen · Abgrenzung polytrop, isentrop total und statisch |
| G06 | (9.5), (9.6), (9.18) S. 166 und 169, (10.38), (10.43) S. 204–205, Abb. 10.11 S. 206 | Komponentenmodell · Kennfeld, korrigierte Größen. GTM 288 K und 1,01325 bar. HBTF verwendet 518,67 °R und 14,695951 psia |

## Ergänzende Originalquellen

| Quelle und genaue Stelle | Zielkapitel und Nutzung |
|---|---|
| NASA Glenn, [Turbine Engine Thermodynamic Cycle – Brayton Cycle](https://www.grc.nasa.gov/www/k-12/airplane/brayton.html), T-s-Diagramm und Stationsbeschreibung 2–3–4–5 | Grundlagen · idealer Kreisprozess, gemeinsame Welle. HBTF ergänzt reale Verluste und zweite Welle |
| NASA Glenn, [Thrust Force](https://www1.grc.nasa.gov/beginners-guide-to-aeronautics/thrust-force/), „General Thrust Equation“, Formel mit Druckterm | Grundlagen · Impuls- und Druckschub. Im Modell Auswertung über beide Düsen |
| MIT Unified Engineering, [§11.4](https://web.mit.edu/16.unified/www/FALL/thermodynamics/notes/node83.html), Gleichung „SFC = mass flow rate of fuel / thrust“, und NASA Glenn, [Specific Fuel Consumption](https://www.grc.nasa.gov/www/k-12/airplane/sfc.html), „TSFC = mdot f / F“ | Bewertungsgrößen · Massenstrom pro Nettoschub, Stundenkonvention |
| MIT Unified Engineering, [§11.6 Performance of Jet Engines](https://web.mit.edu/16.unified/www/FALL/thermodynamics/notes/node85.html), Gleichung η_propulsive = η_overall / η_thermal | Grundlagen · Abgrenzung Vortriebswirkungsgrad, Gesamtwirkungsgrad und TSFC |
| Hendricks und Gray (2019), [pyCycle: A Tool for Efficient Optimization of Gas Turbine Engine Cycles](https://doi.org/10.3390/aerospace6080087), Aerospace 6(8), 87, Abstract | Methodik · gekoppelte Zyklusrechnung und analytische Ableitungen. Konkrete Gleichungen aus Implementierung unten |
| Mathioudakis et al. (2024), [Signatures of Compressor and Turbine Faults in Gas Turbine Performance Diagnostics: A Review](https://doi.org/10.3390/en17143409), Energies 17, 3409, Abstract gemäß [5.3a](../b2_physical_sensitivity_model/RESEARCH_NOVELTY_AND_LIMITATIONS.md) | Diskussion · Abgrenzung zwischen Kennfeldeingriff und realem Fehlerbild |

## Modellquellen für das Methodenkapitel

Alle Links führen zu OpenMDAO/pyCycle 4.4.0, Commit 867f1d6acb340d5a9840ce5a53345aa8893ce133.

- [HBTF](https://github.com/OpenMDAO/pyCycle/blob/867f1d6acb340d5a9840ce5a53345aa8893ce133/example_cycles/high_bypass_turbofan.py#L22-L228), Z. 22–34 CEA und Jet-A(g), 77–88 Schub und Wellen, 149–178 FAR und Matching, 211–228 Newton. Z. 320–375 Entnahmen, HPX und Geometrie.
- [Shaft.compute](https://github.com/OpenMDAO/pyCycle/blob/867f1d6acb340d5a9840ce5a53345aa8893ce133/pycycle/elements/shaft.py#L45-L72), Z. 45–72 Drehmoment, Entnahme und Nettoleistung. [Konstanten](https://github.com/OpenMDAO/pyCycle/blob/867f1d6acb340d5a9840ce5a53345aa8893ce133/pycycle/constants.py#L50-L68), Konversionen und Normzustand.
- [Compressor](https://github.com/OpenMDAO/pyCycle/blob/867f1d6acb340d5a9840ce5a53345aa8893ce133/pycycle/elements/compressor.py#L187-L212), Z. 187–212 Zapfluftarbeit. [Turbine](https://github.com/OpenMDAO/pyCycle/blob/867f1d6acb340d5a9840ce5a53345aa8893ce133/pycycle/elements/turbine.py#L282-L309), Z. 282–309 Kühlluft und Leistung.
- [CEA ThermoAdd](https://github.com/OpenMDAO/pyCycle/blob/867f1d6acb340d5a9840ce5a53345aa8893ce133/pycycle/thermo/cea/thermo_add.py#L112-L190), Z. 112–190 Reaktantenenthalpie und Mischung. [Performance](https://github.com/OpenMDAO/pyCycle/blob/867f1d6acb340d5a9840ce5a53345aa8893ce133/pycycle/elements/performance.py#L53-L71), Z. 53–71 Schub und TSFC.
