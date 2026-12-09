# DS05 Cross-Target-Auswertung ausführen

Die Auswertung benötigt die Datei `N-CMAPSS_DS05.h5` sowie die ursprünglichen Projektordner `b2_results`, `b2_healthy`, `b2_healthy_audit` und `b2_healthy_robustness`. `config_and_data_audit.json` nennt die benötigten Dateien und ihre Prüfsummen. Python, NumPy, pandas, SciPy, scikit-learn, h5py und Matplotlib werden benötigt. Die verwendeten Versionen stehen in der Konfiguration.

Aus dem bestehenden Projektordner `work` kann die Auswertung mit den Skripten in `b2_identifiability/sources` ausgeführt werden. Die Pfade lassen sich auch für PyCharm oder Colab anpassen.

```bash
python b2_identifiability/sources/identifiability_b2_ds05.py --root . --out b2_identifiability
python b2_identifiability/sources/report_identifiability_b2_ds05.py --out b2_identifiability
```

Der erste Befehl überprüft die Eingaben, erstellt die Zielraum- und Fehlerdiagnostik aus gespeicherten Vorhersagen und berechnet die separaten Forests. Vollständige Fold-Dateien werden bei Wiederaufnahme übernommen. Für eine erneute Modellrechnung verwende einen neuen Ausgabeordner. Mit `--omit-training` endet der Befehl nach den beiden deskriptiven Phasen. Der zweite Befehl erstellt die Diagramme und die Modellvergleichstabellen aus den Ausgabedateien. `--phase12-only` erstellt die ersten drei Diagramme.

`target_overlap_matched.csv` enthält einen Datensatz pro Zielraum-Kontrast. `target_overlap_matched_rows.csv` enthält die Messpunkt-Paare innerhalb der W-gestützten Flugpaare für beide LOEO-Richtungen. `evaluation_rows.csv` und `single_forest_predictions_oof.csv` teilen den Schlüssel `h5_row, engine, cycle`. `h5_row` ist nullbasiert. Die Diagramme verwenden die gespeicherten Tabellen.
