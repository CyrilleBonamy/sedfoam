# TODO – contraintes turbulentes isotropes (branche fix/review-bugs)

Termes concernés :
- particules : 2/3 Ct² k_b (modèle Ct, `CtIso` = 0 avec la théorie cinétique) ;
- fluide : −2/3 ρᵇ β k δᵢⱼ en RAS (switch `fluidIsotropicTurbStress` dans
  `constant/forceProperties`, off par défaut, on par défaut dans
  `sedFoam_rbgh_v2`), stocké dans `spherSigmaSGSb` (= partie isotrope SGS en LES).

## Fait

- `113bd45` : switch `fluidIsotropicTurbStress` (remplace `#ifdef FLUIDKISO`),
  Ct² k_b ajouté en `pU` (dans `Rca`). Message « Not compiled » obsolète :
  compilé et testé depuis.
- `ef0a8f9` : en `pU`, les deux termes passent **sur les faces**
  (`phiDraga` / `phiDragb` dans `pU/pEqn.H`), sous la même forme qu'en `pUf` ;
  `Rca` et `Rcb` ne les contiennent plus. Switch ajouté dans `overSedDymFoam`
  (solveur supprimé ensuite par `2344ce3`).

## Validation (5–6 déc. 2026, OpenFOAM v2606)

- Compilation `./Allwmake` : OK, pas d'erreur.
- **Switch = ancien #ifdef** : `sedFoam_rbgh` + `fluidIsotropicTurbStress on`
  et `sedFoam_rbgh_v2` donnent des champs identiques octet par octet
  (1DSheetFlow, 20 s).
- **Non-régression** : 1DSheetFlow (KT, Ct = 0, switch off) identique octet
  par octet à l'ancien binaire à t = 5, 10, 15, 20 s, après chaque modification.
- **Ct² k_b** (1DSheetFlow en rhéologie granulaire, 20 s, Ct = 1) :
  effet Ct=1 vs Ct=0 sur q_s : +25 % en `pU`, +26 % en `pUf` ;
  `pU` vs `pUf` à Ct=1 : 0,4 % (écart propre aux deux algorithmes à Ct=0 : 1,4 %).
- **Terme fluide, 1DSheetFlow 250 s**, ⟨q_s⟩ sur 200–250 s (bruit 1–3 %) :

  | cas | ⟨q_s⟩ (m²/s) |
  |---|---|
  | pU off (tuto) | 1,200e-3 |
  | pU on, aux centres (ancien code) | 1,634e-3 |
  | pU on, sur les faces (nouveau code) | 1,633e-3 |
  | pUf off | 1,191e-3 |
  | pUf on | 1,647e-3 |

  Effet du switch : +36 % (pU), +38 % (pUf). Faces vs centres : −0,1 %.
  pU vs pUf avec switch : −0,9 %. Les cas dérivent encore d'environ +5 %
  entre 200 et 250 s (pas tout à fait stationnaires).
- **LES 3DChannel180** (ancien vs nouveau binaire, moyennes de Favre 30–90 s ;
  runs tués à ~110 s par une recompilation des bibliothèques en parallèle) :
  écart max ⟨u⟩ 2,2 %, u_rms 10,6 %, v_rms 10,9 %, ⟨u'v'⟩ 17 %, du même ordre
  ou plus petit que le bruit statistique (60–90 vs 30–60 : 5–6 % sur ⟨u⟩,
  15–19 % sur u_rms) et de signe opposé aux deux parois → pas d'effet
  systématique détectable. Un effet de l'ordre du % ne serait visible qu'avec
  une moyenne de plusieurs centaines de secondes.
  À t = 1 s, l'écart était concentré dans la maille de paroi : en `pU` l'ancien
  `fvc::div(Rcb)` incluait la face de paroi, alors que `phiDragb` y est mis à 0
  (p_rbgh en zeroGradient).

## À faire

- [ ] Décider pour `endTime 250` dans les `controlDict` de 1DSheetFlow et
      1DSheetFlow_v2 (ne pas commiter les dossiers de temps ni les logs)
- [ ] `1DSheetFlow_v2/constant/forceProperties` : ajouter
      `fluidIsotropicTurbStress on;` (le cas ne dépendrait plus de `sedFoam_rbgh_v2`)
- [ ] Coquille `solver/sedFoamV2/sedFoamV2.C:12` : « on; » → « on. »
- [ ] `3DScour` (seul tuto avec Ct = 1, en `pU`) : résultats modifiés par
      l'ajout de Ct² k_b en `pU`, à relancer / documenter
- [ ] Diagnostics : `writeOutput.H` (`writeMomentumBudget`) et
      `calcFavreAverage.H` recalculent `Rca`/`Rcb` sans Ct² k_b ni 2/3 k →
      bilan non fermé si Ct ≠ 0 ou switch on
- [ ] `spherSigmaSGSb` initialisé à 0 (`createTurbulence.H`) : premier pas de
      temps (et reprise) sans le terme ; initialiser avec `k()` si switch on
- [ ] Longueurs de mélange : k déduit de ν_t avec `nut/(0.8 Lm)`
      (`twophaseMixingLength.C:217`) mais `nut/(0.1 Lm)` dans
      `twophaseMixingLengthBerzi.C:212` et `twophaseMixingLengthConst.C:229`
      (k × 64). Avec le switch, ce k entre dans la quantité de mouvement
      (ex. 1DBedLoadTurb) : vérifier si 0,1 est voulu
- [ ] `sedIncompressibleTurbulenceModel::spherSigmaSGS()`
      (`TurbulenceModels/turbulenceModels/sedIncompressibleTurbulenceModel.C:212`)
      s'appelle lui-même → récursion infinie pour un modèle LES qui ne le
      redéfinit pas (latent, les 4 modèles actuels le redéfinissent)
- [ ] À discuter : en `pU`, `grad(pff)` (`pU/UEqns.H`) et la partie isotrope
      visqueuse de `Rca`/`Rcb` restent aux centres, Gauss inclut la face de
      paroi sans pression pour l'équilibrer (même incohérence que celle
      corrigée pour 2/3 k). Les passer sur les faces modifierait tous les cas
      en rhéologie granulaire en `pU` → même protocole de non-régression
- [ ] `fixedFluxPressure` : `phiDrag` étant mis à 0 avant `setSnGrad`, il se
      comporte comme `zeroGradient` (vitesses correctes, valeur de p à la paroi
      seulement extrapolée). Vérifier si `forcesSedFoam` utilise p à la paroi
- [ ] Pousser les commits locaux (`ef0a8f9`, `2344ce3`, `f961691`)

## Note pratique

Pendant un run long, ne pas recompiler : les exécutables copiés chargent
quand même les bibliothèques de `$FOAM_USER_LIBBIN` (cause du plantage des
LES). Copier aussi les `.so` et lancer avec un `LD_LIBRARY_PATH` dédié.
