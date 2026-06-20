# HP3458A_Analyzer – HP 3458A zajspektrum elemző

HP 3458A mérési CSV fájlok zajspektrum elemző programja.

![Analyzer kimenet](noise_analysis_Short_1N.png)

A **[HP3458A_NPLC_Logger](https://github.com/kvez/HP3458A_NPLC_Logger)** és **[KS34465_Converter](https://github.com/kvez/KS34465_Converter)** által generált CSV fájlokat dolgozza fel.

## Elemzések

| Elemzés | Leírás |
|---------|--------|
| LPSD / Welch ASD | Amplitúdó spektrális sűrűség (V/√Hz) |
| Allan deviáció (OADEV) | Overlapping OADEV, IEEE 1139 szerint |
| Integrált RMS zaj | Adott sávban integrált zajszint |
| Spur analízis | Csúcsdetekció, SFDR számítás |
| Lineáris drift | Mérési sor lineáris trendvonala |
| Zajtípus osztályozás | OADEV meredekség alapján (flicker / white / random walk) |

## Bemeneti CSV formátum

```
# HP 3458A NPLC Logger
# Fs: XX.XX SPS
sample_index,voltage_V
0,+1.001956456e+01
```

## Követelmények

```
pip install numpy pandas matplotlib scipy
pip install lpsd   # opcionális – jobb frekvencia-felbontás
```

## Futtatás

```bat
python analyze.py
```

## Build (önálló exe)

```bat
build.bat
```

Kimenet: `dist\HP3458A_Analyzer.exe`

> **Megjegyzés:** Az `analyze.spec` a `lpsd\ltpda_dft.dll` DLL-t `C:\Python311\...` elérési útról veszi.
> Build előtt ellenőrizd az elérési utat a spec fájlban.
