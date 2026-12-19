# MuonDIS TRY2026 – Daten von AM (ammagnan)

Info aus AMs Nachricht, erhalten 2026-10-25.

## Status

- Das sind dieselben Daten, aus denen AM die Cut-Tabellen auf den Folien gemacht hat.
- AM hat mehr Events nachprozessiert, aber einige Jobs sind gecrasht und der Replay-Schritt ist noch nicht abgeschickt.
- **Bis dahin diese Daten nehmen und auf die finale Produktion warten.**

## Daten

```
/eos/experiment/ship/user/ammagnan/MuonDIS/TRY2026/261017/*/*/*/sim_*disreplay_gen.root
```

Beispiel:
```
/eos/experiment/ship/user/ammagnan/MuonDIS/TRY2026/261017/sim_00363d30-9a85-4779-abe6-82dcd5f61f5f/1/9/sim_muonDis_cudaMu_TRY2026_evt12500_25000_evt2250_2500_disreplay_gen.root
```

- **Manche Dateien sind leer, das ist normal:** Beim Aufteilen liefen Subjobs auf Events, die es nicht gab. Für die nächste Produktion ist das behoben.

## Normierung

Die Metadaten stehen in jeder Datei:

```
root [1] cbmsim->GetUserInfo()->ls()
OBJ: TList    UserInfo
 OBJ: TList    muDIS_normalization
  OBJ: TList    053632e8-ca78-11f1-a0ee-a7d0b9bcbeef
   OBJ: TNamed    stage    NewMuDISGenerator
   OBJ: TParameter<Long64_t>    input_muons = 250
   OBJ: TParameter<double>    sum_weights = 8204.73
   OBJ: TParameter<double>    sum_weights_squared = 4.47016e+06
  OBJ: TList    d233264e-ca0e-11f1-bcfc-e8d2b9bcbeef
   OBJ: TNamed    stage    prepareEvents
   OBJ: TParameter<Long64_t>    input_muons = 12500
   OBJ: TParameter<double>    sum_weights = 347166
   OBJ: TParameter<double>    sum_weights_squared = 1.63738e+08
  OBJ: TParameter<int>    version = 1
  OBJ: TParameter<int>    preparation_complete = 1
```

- **Den Block `stage = prepareEvents` nehmen**, NICHT `NewMuDISGenerator`. Letzterer gilt nur für den einen Subjob mit 250 Events.
- Eine Eingabedatei ("disgen") enthält **12500 Myonen**. Nach dem disgen-Schritt fallen Myonen mit niedrigem p raus, es bleiben eher ~10k.
- Jede disgen-Datei ist auf Subjobs mit je 250 Events aufgeteilt. Daher kommen auch die leeren Dateien.

### Wie normieren

- **Alle Dateien prozessiert** → die Normierung stimmt automatisch.
- **Nur ein Teil prozessiert** → pro disgen-Datei normieren und dabei immer **alle** Subjobs dieser disgen-Datei mitnehmen.
- Laut AM sind die Subjobs im Replay-Schritt bisher immer durchgelaufen, ohne zufällige Abstürze.

- Alle Subjobs einer disgen-Datei tragen denselben `prepareEvents`-Eintrag (dieselbe UUID). `sum_weights` deshalb **nur einmal pro UUID** zählen. So macht es auch AM (`combine_normalization` in `analyseEvents.py`).
- Per Spill: `f_w = target_sum_weights / Σ sum_weights(prepareEvents)` mit `target_sum_weights = 6241572595.8` und `weight_factor = 3.6e-6`, beides aus AMs `production/analyse.yaml`.

## Aufgabe

- Die Cuts von AMs Folien auf diese Daten anwenden und die Tabellen nachbauen.
- Wenn die finale Produktion da ist, alles damit wiederholen.

## Skript: `muDIS_cutflow.py`

- Baut die Cutflow-Tabellen der Folien nach, Steps 0–5, pro Material und nach Paar-Herkunft.
- Selektion und Gewichte sind 1:1 aus AMs `newMuonDIS/analyseEvents.py` übernommen (github.com/amagnan/FairShip, Branch `AM-devAna`, Commit `7adb7487c`), ohne die UBT/SBT-Veto-Diagnostik.
- Gegen AMs `pairs.csv` geprüft (erste 5000 Events einer Datei): Paare und Gewichte sind identisch.

Ablauf mit HTCondor, aus diesem Ordner abschicken:
```bash
condor_submit condor_cutflow.sub      # 100 Jobs -> out_261017/job_<n>.json
# wenn alle fertig sind:
condor_submit condor_merge.sub        # -> out_261017/cutflow_261017.txt
```
- Andere Produktion, z. B. die finale: `condor_submit condor_cutflow.sub NJOBS=200 PRODUCTION=/eos/experiment/ship/user/ammagnan/MuonDIS/TRY2026/261021 OUTDIR=/afs/cern.ch/work/j/jaweiss/private/MuonBackground/AM/out_261021`. Den Merge dann mit denselben `NJOBS` und `OUTDIR` abschicken.
- Fertige Jobs werden beim erneuten Abschicken übersprungen. Der Merge bricht ab, solange eine `job_<n>.json` fehlt.
