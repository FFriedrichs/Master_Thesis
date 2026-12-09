# Zuordnung pyCycle zu den beobachtbaren DS05-Sensoren

Die DS05-Bezeichnungen und Einheiten folgen Tabelle 5 der Datenpublikation. Die unten aufgeführten pyCycle-Pfade beziehen sich auf `OD_full_pwr` im offiziellen High-Bypass-Referenzmodell. Die Analoga treffen die thermodynamische Größe und die nominale Station. Geometrie, Kennfelder, Sensorrauschen und Regelung sind die des Referenzmodells beziehungsweise fehlen in der Simulation. [Arias Chao et al., Data 2021, 6, 5, Tabelle 5](https://doi.org/10.3390/data6010005)

| DS05-Signal | pyCycle-Pfad | Einheit | Zuordnung |
|---|---|---|---|
| T24 | `lpc.Fl_O:tot:T` | °R | Gesamttemperatur am LPC-Austritt. Separate Ausgabe `hpc_Tt_in_degR` nach dem Übergangskanal. |
| T30 | `hpc.Fl_O:tot:T` | °R | Gesamttemperatur am HPC-Austritt. |
| T48 | `hpt.Fl_O:tot:T` | °R | Gesamttemperatur am HPT-Austritt. |
| P24 | `lpc.Fl_O:tot:P` | psia | Gesamtdruck am LPC-Austritt. `hpc_Pt_in_psia` folgt erst hinter dem verlustbehafteten Übergangskanal. |
| Ps30 | `hpc.Fl_O:stat:P` | psia | Berechneter statischer Flächendruck am HPC-Austritt. Die Umrechnung hängt von der gelösten Strömung und der vorgegebenen Querschnittsfläche ab. |
| Nc | `balance.hp_Nmech` | rpm | Mechanische Drehzahl der Hochdruckwelle. |
| Wf | `burner.Wfuel` | lbm/s | Kraftstoffmassenstrom des einzigen Brenners. Die Datenpublikation gibt pps an. |

Zusätzlich protokolliert das Skript den Gesamtdruck am HPC-Austritt (`hpc.Fl_O:tot:P`, `Pt30_psia`), den **korrigierten HPC-Eintrittsmassenstrom** (`hpc.Wc`), den unkorrigierten Eintrittsmassenstrom und den Nettoschub (`perf.Fn`). Der korrigierte Strom ist ein gelöstes Modellergebnis in lbm/s und folgt der Definition `Wc = W · sqrt(Tt / 518,67 °R) / (Pt / 14,695951 psia)`. `s_Wc` ist der dimensionslose Kennfeldfaktor. `Pt30`, beide HPC-Massenströme und `Fn` sind in den sieben oben genannten beobachtbaren DS05-Signalen nicht enthalten. Die lokale Kondition für die DS05-Analoga verwendet deshalb genau die sieben Tabellenzeilen. [pyCycle 4.4.0, Compressor](https://github.com/OpenMDAO/pyCycle/blob/4.4.0/pycycle/elements/compressor.py)

`Ps30/P24` bleibt ein empirischer Druckindikator aus statischem HPC-Austrittsdruck und Gesamtdruck am LPC-Austritt. Das aus pyCycle intern verfügbare HPC-Gesamtdruckverhältnis verwendet die beiden HPC-Gesamtdrücke.
