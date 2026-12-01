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

## Zonder Docker

```bash
pip install -r requirements.txt
```

```bash
python bam_depth_report.py sample.bam -o sample.coverage.html
```

De index (`sample.bam.bai`, `sample.bai` of `.csi`) wordt automatisch naast de BAM gezocht. Staat hij ergens anders, geef hem dan op met `-i`.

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

## Testen

```bash
python tests/make_test_data.py
```

```bash
docker run --rm --user $(id -u):$(id -g) -v "$PWD/tests/data":/data bamalyze test.bam --bed targets.bed
```

Het script maakt een kleine synthetische BAM met index en een BED in `tests/data/`. In de BAM zit een gat zonder reads, een contig met lagere depth, een chrM met hoge depth en een leeg contig.

## Snelheid

Per proces worden ongeveer 1 miljoen reads per seconde verwerkt. Een 30× genoom kost met één proces zo'n 10 minuten; met `-p` gaat het sneller. Het geheugengebruik hangt af van `--window` (standaard 5 Mb per proces) en blijft klein.
