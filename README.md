# BAMalyze

Maak een interactief **depth & coverage-rapport (HTML)** van een BAM-bestand en de index ervan.

Het rapport is één los HTML-bestand dat offline werkt. Er staan in:

- **kerncijfers**: gemiddelde en mediane depth, percentage basen ≥1×, ≥10×, ≥20× en ≥30×, uniformiteit en het aantal gemapte reads
- **coverage-breedte**: percentage basen met minstens X depth
- **depth-verdeling**: histogram, met of zonder 0×-posities
- **depth langs het contig**: profiel per contig, met contig-keuze en pieken afkappen
- **gemiddelde depth per contig**: klik op een balk om het profiel te openen
- **tabel per contig** die je kunt sorteren
- met een BED-bestand ook de **doelregio's met de laagste depth**
- **N50/N90 en L50/L90** van de referentie of assemblage (de contigs in de BAM-header), plus het aantal contigs, de langste contig en het GC-gehalte
- **N50/N90 van de leeslengte**, nuttig bij long reads (Nanopore of PacBio)
- **vergelijking met [qc.watch](https://www.qc.watch/species/)** voor bacteriële genomen: genoomgrootte, N50, aantal contigs, langste contig en GC% krijgen PASS, WARN of FAIL volgens de drempels van de soort. Ook de coverage wordt afgezet tegen de verwachte genoomgrootte.

Depth wordt geteld zoals `samtools depth -a`. Reads die unmapped, secondary, QC-fail of duplicaat zijn tellen niet mee. Deleties en introns (CIGAR `D`/`N`) tellen niet als gedekt.

## Met Docker

Image bouwen:

```bash
docker build -t bamalyze .
```

Starten vanuit de map waar je BAM en index staan. Die map wordt in de container gekoppeld als `/data`:

```bash
docker run --rm --user $(id -u):$(id -g) -v "$PWD":/data bamalyze sample.bam -o sample.coverage.html
```

Met doelregio's, MAPQ-filter, 8 processen en TSV-uitvoer:

```bash
docker run --rm --user $(id -u):$(id -g) -v "$PWD":/data bamalyze sample.bam --bed targets.bed -q 20 -p 8 --tsv-prefix sample
```

Alle opties bekijken:

```bash
docker run --rm bamalyze --help
```

> `--user $(id -u):$(id -g)` zorgt dat het rapport op Linux met jouw rechten wordt geschreven. Op Docker Desktop (macOS en Windows) kun je het weglaten. Alle paden die je meegeeft moeten binnen de gekoppelde map liggen.

## Genoomviewer (IGV)

Het rapport bevat een ingebouwde IGV-viewer (igv.js) om de reads zelf te bekijken. Klik in *Depth langs het contig* op een positie, of op een regio in de BED-tabel, en de viewer springt erheen.

**De reads zitten in het rapport zelf.** BAMalyze bouwt een afgeslankte kopie van de BAM in: van elke read die door de read-filters komt alleen de positie, CIGAR, flags, MAPQ en naam, zonder sequenties, basekwaliteiten en tags. De viewer toont de reads dus direct bij openen, en je kunt inzoomen tot op de base. De coverage in IGV is gelijk aan de depth in het rapport. Basen en mismatches zie je niet, want de viewer heeft geen referentiesequentie (alleen contignamen en -lengtes). Voor een bacterieel genoom kost dit een paar MB; het *E. coli*-voorbeeld (60.765 long reads, 54×) wordt een rapport van 7,7 MB.

Het rapport blijft één los HTML-bestand en werkt offline; delen kan door alleen het HTML-bestand te sturen.

Grote datasets (bijvoorbeeld een menselijk genoom) worden niet ingebouwd zodra de afgeslankte BAM groter wordt dan `--igv-max-mb` (standaard 25 MB). Sleep dan de `.bam` en de index (`.bai`/`.csi`) samen op de kaart *Genoomviewer*, of kies ze met de knop. igv.js leest alleen de stukken die in beeld zijn; er wordt niets geüpload. Dat kan ook altijd om een andere BAM te bekijken.

- `--igv-max-mb 0`: geen reads inbouwen; de viewer blijft, en je sleept de BAM erin.
- `--no-igv`: helemaal geen genoomviewer (ook geen lege kaart); het rapport is dan ongeveer 1,5 MB kleiner, plus de ingebouwde reads.

## Vergelijking met qc.watch

Geef de soort op zoals hij op qc.watch staat. Met `--reference` (de FASTA waarop gemapt is) wordt ook het GC-gehalte vergeleken:

```bash
docker run --rm --user $(id -u):$(id -g) -v "$PWD":/data bamalyze sample.bam --species "Escherichia coli" --reference assembly.fasta
```

Alle beschikbare soorten (ruim 300 bacteriesoorten):

```bash
docker run --rm bamalyze --list-species
```

Wat er vergeleken wordt:

| Meting | Uit de BAM | Bij qc.watch |
|---|---|---|
| Genoomgrootte | som van de contiglengtes in de header | `Genome_Size` |
| N50 | N50 van de contigs in de header | `N50` |
| Aantal contigs | aantal contigs in de header | `no_of_contigs` |
| Langste contig | langste contig in de header | `longest` (alleen ondergrens, zie hieronder) |
| GC-gehalte | uit `--reference` | `GC_Content` |
| Coverage t.o.v. verwacht genoom | gedekte basen (≥1×) en uitgelijnde basen ÷ mediane genoomgrootte van de soort | `Genome_Size` (mediaan) |

De drempels komen uit `https://static.qualibact.org/static/species/<Soort>/qualibact-v1.0/` en worden tijdens het draaien opgehaald, dus de container heeft internet nodig. Werk je offline, download dan `<Soort>_metrics.csv` en `summary.csv` vooraf en geef de map op met `--qc-dir`.

qc.watch geeft geen drempel voor de langste contig. BAMalyze gebruikt daarom de statistische grenzen uit `summary.csv`, maar alleen de **ondergrenzen**: een korte langste contig wijst op een versnipperde assemblage. Een langere langste contig, tot en met een compleet chromosoom, is juist beter en geeft geen WARN of FAIL. Bij N50 en het aantal contigs past qc.watch zelf ook maar één kant toe.

> De vergelijking van genoomgrootte, N50 en het aantal contigs is alleen zinvol als de reads gemapt zijn op een **assemblage van hetzelfde sample**. Bij mapping op een externe referentie zijn vooral de coverage-cijfers t.o.v. het verwachte genoom informatief.

## Zonder Docker

```bash
pip install -r requirements.txt
```

```bash
python bam_depth_report.py sample.bam -o sample.coverage.html
```

De index (`sample.bam.bai`, `sample.bai` of `.csi`) wordt automatisch naast de BAM gezocht. Staat hij ergens anders, geef hem dan op met `-i`.

Je kunt BAMalyze ook als pakket installeren. Dan heb je het commando `bamalyze`, met dezelfde opties:

```bash
pip install .
```

```bash
bamalyze sample.bam -o sample.coverage.html
```

## Opties

| Optie | Betekenis | Standaard |
|---|---|---|
| `-i, --index` | BAM-index (.bai/.csi) | naast de BAM |
| `-o, --output` | HTML-uitvoer | `<bam>.coverage.html` |
| `-b, --bed` | Alleen over doelregio's rekenen (exoom of panel), met statistieken per regio | – |
| `-c, --contigs` | Komma-gescheiden lijst van contigs | alle |
| `--min-contig-length` | Sla kortere contigs over | 0 |
| `-q, --min-mapq` | Minimale mapping quality | 0 |
| `--include-duplicates` | Duplicaten meetellen | uit |
| `--exclude-flags` | SAM-flags om uit te sluiten | `0x704` |
| `-t, --thresholds` | Depth-drempels | `1,5,10,20,30,50,100` |
| `-p, --processes` | Aantal contigs dat tegelijk wordt verwerkt | 1 |
| `--bins` | Bins per contig in het depth-profiel | 1000 |
| `--max-plot-contigs` | Hoeveel (langste) contigs een profiel krijgen | 50 |
| `--tsv-prefix` | Schrijf ook `<prefix>.contigs.tsv` (en `.regions.tsv`) | – |
| `--title` | Titel van het rapport | bestandsnaam |
| `-s, --species` | Soort voor de vergelijking met qc.watch, bv. `"Escherichia coli"` | – |
| `-r, --reference` | Referentie-FASTA voor het GC-gehalte | – |
| `--qc-scheme` | QC-schema van qc.watch | `qualibact-v1.0` |
| `--qc-dir` | Map met lokaal opgeslagen qc.watch-CSV's (offline) | – |
| `--list-species` | Toon de soorten op qc.watch en stop | – |
| `--no-igv` | Laat de genoomviewer (IGV) weg; rapport ~1,5 MB kleiner | aan |
| `--igv-max-mb` | Bouw de reads (zonder sequenties) in voor de genoomviewer, tot dit aantal MB; `0` = niet inbouwen | 25 |

Met `--tsv-prefix` worden ook `<prefix>.summary.tsv` (assemblage- en read-statistieken) en `<prefix>.qcwatch.tsv` geschreven.

## Projectstructuur

De code staat in het pakket `src/bamalyze/`. Elke module heeft één taak:

| Module | Verantwoordelijkheid |
|---|---|
| `cli.py` | Opdrachtregel: opties inlezen en controleren, voortgang en samenvatting tonen, foutcodes |
| `pipeline.py` | Eén analyse van begin tot eind: `AnalysisConfig` erin, `AnalysisResult` eruit. Geen argparse en geen uitvoerbestanden |
| `bam.py` | Index zoeken, header- en indexgegevens lezen (`BamInfo`), SAM-flags |
| `regions.py` | BED-bestanden lezen en regio's samenvoegen |
| `depth.py` | Depth per base berekenen, per venster, eventueel in parallelle processen |
| `stats.py` | Pure statistiek zonder I/O: depth-samenvatting, N50/N90, leeslengtes |
| `reference.py` | GC-gehalte uit een FASTA, controle tegen de BAM-header |
| `qcwatch.py` | Drempels van qc.watch ophalen en vergelijken (PASS/WARN/FAIL) |
| `visualization.py` | Gegevens voor de grafieken klaarzetten (depth-profielen, histogram) |
| `report.py` | De JSON voor het rapport opbouwen en de HTML schrijven |
| `templates/report.html` | Opmaak en grafieken van het rapport (HTML, CSS en JavaScript) |
| `tsv.py` | TSV-exports (`--tsv-prefix`) |
| `igv.py` | Afgeslankte BAM (zonder sequenties) bouwen om in de genoomviewer in te bouwen |
| `vendor/igv.min.js` | igv.js 3.8.10 (MIT, zie `vendor/IGV-LICENSE`), wordt in het rapport ingebouwd |

`bam_depth_report.py` in de hoofdmap start dezelfde CLI, zodat bestaande opdrachten blijven werken.

**Een nieuwe QC-metriek toevoegen** gaat meestal zo: de berekening als pure functie in `stats.py` (of in `depth.py` als je de reads zelf nodig hebt), aanroepen en opslaan in `pipeline.py`, doorgeven in `report.py` en tonen in `templates/report.html`.

## Testen

De unit tests draaien zonder internet. Ze maken zelf kleine BAM-bestanden met reads waarvan de verwachte depth met de hand is uitgerekend:

```bash
pip install -e . pytest
```

```bash
pytest
```

Of met uv:

```bash
uv run pytest
```

Voor grotere testdata is er een script:

```bash
python tests/make_test_data.py
```

```bash
docker run --rm --user $(id -u):$(id -g) -v "$PWD/tests/data":/data bamalyze test.bam --bed targets.bed
```

Het script maakt een kleine synthetische BAM met index en een BED in `tests/data/`. In de BAM zit een gat zonder reads, een contig met lagere depth, een chrM met hoge depth en een leeg contig.

Er komt ook een nagebootste *E. coli*-assemblage met long reads bij, om N50/N90 en qc.watch te testen:

```bash
docker run --rm --user $(id -u):$(id -g) -v "$PWD/tests/data":/data bamalyze ecoli_like.bam --species "Escherichia coli" --reference ecoli_like.fasta
```

## Snelheid

Per proces worden ongeveer 1 miljoen reads per seconde verwerkt. Een 30× genoom kost met één proces zo'n 10 minuten; met `-p` gaat het sneller. Het geheugengebruik hangt af van `--window` (standaard 5 Mb per proces) en blijft klein.
