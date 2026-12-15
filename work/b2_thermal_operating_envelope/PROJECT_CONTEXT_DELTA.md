# Übergabe an die Forschungskoordination · Physics & Energy 6.2a

15.12.2026 · Aufbau auf research/physics-energy-6.1 bei 9c28631d7825886352c288fc8d7ddd454b2b0a3a. Die Änderung ist auf work/b2_thermal_operating_envelope beschränkt. Keine DS05-Daten, keine Anpassung der zentralen Projektdateien.

**Frage.** Wie viel Schub bleibt beim stationären HBTF verfügbar, wenn die HPC-Kartenfaktoren getrennt oder gemeinsam sinken und die modellinterne T4 auf 2857 °R begrenzt wird?

**Bestätigt.** 72 historische Zustände in 35 Feldern reproduziert. 81 Schubanforderungen auf einem 3×3-Faktorraster und neun Sollpunkten. Sechs Flugbedingungen ergeben 54 Lastpfade mit 220 T4-Stützen. Alle Pfade erfüllen die Monotonieprüfungen. Zwei Erstversuche wurden verworfen und nach Halbierung des Lastschritts bestanden. 45 Fälle haben positive Reserven, vier gesunde Fälle liegen am Rand, 32 überschreiten die Schranke. Die thermische und die Schubklassifikation stimmen durchgehend überein. START bei je 2 % Verlust hat das größte Defizit mit 24,09 K und 912,41 lbf. In den fünf dann zulässigen Fällen beträgt der Mehrverbrauch 0,924 bis 1,662 %.

**Bedeutung für die Diagnose.** Am glatten aktiven Rand ist der Rang der beiden Margenzeilen höchstens eins. Für START und STEIG_MITTEL ist diese Beziehung numerisch bestätigt. Zwei gut geschätzte Reserven können mit einer fehlerhaften Aufteilung zwischen Effizienz und Durchsatz einhergehen. Von 60 geprüften Ableitungskomponenten sind 36 freigegeben. Einschränkungen betreffen REF, REISE_M07, STEIG_TIEF, zugeordnete Teillastgrenzen und die Zulässigkeit des Verbrauchs am Rand.

**Entscheidungsvorschlag.** Die Astrechnung ist als deterministisches Modellszenario verwendbar. Das Limit ist keine EGT-Grenze. Eine vollständige Flugbereichs- oder Missionsaussage ist ausgeschlossen. Die [Folgestudie 6.2b](PHASE62B_UNCERTAINTY_PROTOCOL_DRAFT.md) ist nur entworfen. Die Koordination entscheidet über neue Schubanforderungen nahe der Grenze, synthetische Fehler und Bewertungskriterien. Eine Abbildung zu Diagnoseparametern und deren Unsicherheit ist offen.

[Bericht](OPERATING_ENVELOPE_REPORT.md) · [Daten](results/envelope.csv) · [Prüfung](SOLVER_AND_BOUNDARY_AUDIT.md) · [Formeln](FORMULA_CATALOG_DELTA.md) · [Quellen](SOURCE_REGISTER_DELTA.md) · [Reproduktion](AUSFUEHRUNG.md)
