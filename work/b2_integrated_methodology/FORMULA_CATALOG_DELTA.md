# Formelkatalog · Ergänzung 6.3a

Die Nummern beziehen sich auf die [vierseitige Herleitung](INTEGRATED_DERIVATIONS.pdf). T bezeichnet etablierte Theorie, P eine frühere Projektableitung, V eine vorgeschlagene Festlegung dieser Phase, N eine numerische Beobachtung. Die Detailgleichungen stehen im [mathematischen Entwurf](INTEGRATED_METHODOLOGY.md). Die Kennungen ergänzen den [zentralen Katalog](../../MATHEMATICAL_FORMULA_CATALOG.md) nur in diesem Verzeichnis.

| ID | Gleichungen | Einordnung und Geltung |
|---|---|---|
| I01 | (1) | T für den Koordinatenwechsel. P für die foldlokale DS05-Standardisierung. V für die Wahl 0,01 je pyCycle-Faktor. Einheiten der Richtungsanalyse sind immer skaliert. |
| I02 | (2) und Gleichgewichtsstörung | T für implizite Differentiation, P für P01/P02 und E61.3–4 mit konstantem Schub und freiem FAR. |
| I03 | (3)–(5) | P für P03, Phase 5.1 und 5.5a. Die bilineare Abbildung folgt exakt aus dem absoluten Nc-Gain auf einer affinen Sensorantwort. V für die Verwendung einer lokalen HBTF-Tangente, der Rauschgewichte und der Suchbox. |
| I04 | (6)–(7) | T für die gewichteten Normalgleichungen und das Schur-Komplement mit einer regulären Störblockmatrix. |
| I05 | (8)–(10) | P für P04 und 5.6a T1–T3. T für die lineare Fortpflanzung von Mittel und Kovarianz. Der Kalibrieranteil hat negatives Vorzeichen bei Fehlerdefinition Ablesung minus wahrer Gain. Aktive Grenzen und falsche Modellgewichte schränken die Varianzaussage ein. |
| I06 | (11)–(13) und (19) | P für 6.1 E61.3–4, 6.2a E04–06 und 6.2b U01/U03. Nur signierte Margen. Bei gleichem Lastzustand und positiver Schubsteigung ergibt sich Rang eins der beiden Reservezeilen. |
| I07 | (14)–(16) | P für 6.2b U02, U04–06 einschließlich Nullbändern und gemeinsam zulässiger Auswahl. V für die explizite Verbindung des skalierten J2-Operators mit der Fn-Antwort und den Vergleich zweier vom Zentrum versetzter Zustände. T für die Kettenregel. |
| I08 | (17)–(18) | T für normierte Projektion und Spektralzerlegung. V für die gemeinsame Auswertung je Lastzustand, Gain-Modell und physikalischer Ausgabe. Der Buchstabe R mit Modenindex bezeichnet eine skalierte Empfindlichkeit. R mit Zusatz lin bezeichnet das Restglied. |
| I09 | Abschnitt 11 und Ergebnistabellen | N für sämtliche Zahlen aus Fits, Eigenwerten, Richtungen und Folgen. Die verwendeten Betragsmittel und Maxima sind T, siehe U07. Die Bedingung auf identische Paare ist V auf Basis U05. |

Zahlen des [Protokolls](PHASE63A_PROTOCOL.md) sind Versuchsentscheidungen oder übernommene numerische Schranken. Zahlen der historischen Vergleichstabelle sind Beobachtungen unter den jeweiligen Vorgängerprotokollen. [Quellen und Literaturgrenzen](SOURCE_REGISTER_DELTA.md)
