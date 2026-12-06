# Récapitulatif – maillages dynamiques dans sedFoam (branche fix/review-bugs)

Sessions des 5 et 6 décembre 2026. OpenFOAM v2606 (ESI).

## 1. Point de départ

- `sedFoam_rbgh` (solveur principal) : maillage statique uniquement
  (`createMesh.H`, pas de `mesh.update()`). Un `dynamicMeshDict` était ignoré.
- `overSedDymFoam_rbgh` : solveur séparé pour l'overset et le morphing, copie
  divergente du solveur principal (environ 150 lignes de différence dans
  `pEqn.H`, physique différente : équation de alpha, `ddtCorr`, masse
  ajoutée…).
- Défauts relevés dans `overSedDymFoam` :
  - flux relatifs/absolus incohérents (flux rendus absolus deux fois, convection
    de la quantité de mouvement avec le flux absolu, `phi` rendu relatif deux fois) ;
  - `correctPhiSed` appliqué à un flux relatif ;
  - `checkMeshCourantNo`, `ddtCorr` et `oversetAdjustPhi` lus mais jamais utilisés ;
  - dans `interpolatedFaces.H`, seul `HbbyA` était corrigé (pas `HabyA`) ;
  - AMI et raffinement automatique non supportés (plantage).

## 2. Commits

| Commit | Contenu |
|---|---|
| `ef0a8f9` | Modifications en cours au début de la session : contraintes turbulentes isotropes sur les faces dans `pU` (Ct² k_b, 2/3 k ou SGS du fluide), `fluidIsotropicTurbStress` dans overSedDymFoam |
| `2344ce3` | Maillages dynamiques dans `sedFoam_rbgh`, suppression d'`overSedDymFoam` |
| `f961691` | Tutoriaux `2DMixerAMI` (AMI) et `3DSettlingCloudAMR` (raffinement automatique) |
| `e519796` | Flux cohérents à travers les interfaces cyclicAMI (conservation de la masse) |
| `e3b43b0` | Documentation (`consistentAMIFlux`, README 2DMixerAMI) |
| `bf64dd4` | Modèles RAS diphasiques : `Sp(div(U))` avec le flux absolu (maillages mobiles) |

Rien n'a été poussé. Non commités : `tutorials/RAS/1DSheetFlow*/system/controlDict`
(endTime 250), les dossiers de résultats de 1DSheetFlow, ce fichier et
`TODO_dynamicMesh.md`.

## 3. Solveur fusionné (commit 2344ce3)

Choix validés avec toi : physique de `sedFoam_rbgh`, suppression
d'`overSedDymFoam`.

- **Maillage** : `createDynamicFvMesh.H`. Sans `dynamicMeshDict` on a un
  `staticFvMesh` et rien ne change.
- **`moveMesh.H`** (début de pas de temps) : `mesh.controlledUpdate()`, puis si
  le maillage change :
  - masques overset ;
  - `gh` ;
  - référence de pression et champs non mappés après changement de topologie ;
  - flux absolus des phases reconstruits depuis `Ufa`/`Ufb` ;
  - conditions limites des parois mobiles (`correctUphiBCs`) ;
  - `correctPhi` optionnel ;
  - flux rendus relatifs.
- **Convention des flux** (comme `pimpleFoam`) : flux relatifs pour le
  transport (alpha, quantité de mouvement, Theta, turbulence) ; flux absolus pour
  l'équation de pression, le couplage de traînée et les termes en div(U)
  (`Sp(div(phi))`, y compris dans les modèles de théorie cinétique et de
  rhéologie granulaire) ; `ddtCorr` avec les vitesses de face sur maillage
  dynamique.
- **Overset** : stencil et masques actifs seulement si le maillage est overset
  (le dictionnaire `oversetInterpolation` n'est plus exigé ailleurs) ;
  `massFluxInterpolation` et `oversetAdjustPhi` câblés ; bug `HabyA` corrigé.
- **Changements de topologie** : plusieurs champs portent un nom déjà
  utilisé (`pa`, `mua`, `lambda`, `delta`, `CohesionDistrb`, `nu` de la phase b),
  ne sont donc pas enregistrés et n'étaient pas mappés, d'où une corruption
  mémoire. Ils sont redimensionnés par `kineticTheoryModel::topoChange`,
  `granularRheologyModel::topoChange` et `topoChangeField`.
- **Options PIMPLE** : `correctPhi`, `checkMeshCourantNo`,
  `massFluxInterpolation`, `oversetAdjustPhi`, `adjustZone` et
  `consistentAMIFlux`.
- **Abandonné** (n'existait que dans overSedDymFoam, aucun tutoriel ne
  l'utilisait) : MRF, `nuFraExp` dans `pU`.
- **Fichiers associés** : tutorialsDyM basculés sur `sedFoam_rbgh`, README,
  `doc/install.doc`, `doc/tutorials_DyM.doc`, `Allwmake` et `Allwclean` mis à
  jour.

## 4. Validation

- **Non-régression statique** : 8 cas (granulaire, théorie cinétique, RAS, LES,
  `faceMomentum`, 2D en parallèle) identiques bit à bit à la référence, à chaque
  étape, y compris après la correction AMI. La référence est le commit
  `ef0a8f9`, recompilé avec ses propres bibliothèques (attention : l'ajout d'un
  membre à `granularRheologyModel` casse l'ABI, un ancien binaire ne peut pas
  utiliser les nouvelles bibliothèques).
- **Piston oscillant** (maillage déformé, colonne ouverte) : masse de sédiment
  conservée et vitesse du piston exacte sur toutes les faces. L'ancien
  `overSedDymFoam` perdait 2,3 % (et jusqu'à 10 % pendant la période).
- **AMI** : l'ancien solveur plantait au 1er pas. Voir la section 5.
- **Raffinement automatique** (granulaire laminaire ; théorie cinétique + k-ε,
  34 raffinements et 3 déraffinements ; reprise de calcul) : masse conservée,
  Valgrind propre.
- **Tutoriaux DyM existants** (2DRotor, FallingSphereOverset et
  FallingSphereMorphing, 100 à 200 pas) : ils tournent, vitesse de la sphère
  proche de l'ancien solveur. Ce n'est pas une validation complète.

## 5. Dérive de masse avec l'AMI : cause et correction (commit e519796)

**Symptôme** : −0,44 % de sédiment après 2 tours dans `2DMixerAMI`, et une
dérive qui croît très vite avec le pas de temps.

**Diagnostic** (copie instrumentée du solveur) :
1. Toute la perte passe par l'interface AMI : ΔM = −dt·(flux de alpha sur
   AMI1+AMI2) exactement ; parois et écrêtages négligeables.
2. Les flux des deux côtés de l'interface sont calculés indépendamment
   (normales, aires, valeurs interpolées). La somme AMI1 + AMI2 n'est pas nulle,
   en particulier pour le flux prédit `phiHbyA`. La correction de pression,
   elle, est conservative (10⁻¹²).
3. Dans un domaine fermé, l'équation de pression ne peut pas retirer ce terme
   source net, et `correctPhi`/`adjustPhi` non plus (pas de sortie).
4. C'est un défaut d'OpenFOAM : `pimpleFoam` seul sur le tutoriel
   `mixerVesselAMI2D` accumule une erreur de continuité de 1,7·10⁻² en 2 s.
   Écartés côté sedFoam : `ddtCorr`, couplage de traînée, reconstruction des
   flux après rotation. Un maillage tournant en bloc (sans glissement) conserve
   la masse.

**Correction** : `solver/consistentAMIFlux.H`. Pour chaque paire AMI, la
densité de flux de chaque face est remplacée par la moyenne de sa valeur et de
l'opposé de celle de l'autre côté, interpolée par l'AMI. La somme
AMI1 + AMI2 devient nulle par construction. Elle est appliquée à `phiaHbyA`,
`phibHbyA`, `phiHbyA`, aux flux de phase en fin de correcteur et après le
mouvement du maillage. Switch PIMPLE `consistentAMIFlux` (défaut `true`),
sans effet sans patch AMI.

**Résultats** (2 s, 2 tours) :

| Cas | Dérive de alpha moyen | Erreur de continuité cumulée |
|---|---|---|
| sans correction (`consistentAMIFlux no`) | −4,4·10⁻³ | 3,7·10⁻³ |
| tutoriel livré, MPI 4 procs, maxDeltaT 2,5e-4 | −4·10⁻⁶ | −2,8·10⁻⁸ |
| série, dt fixe 2,5e-4 | < 10⁻⁶ | −6,9·10⁻⁹ |
| maxDeltaT 1e-3 | +4·10⁻⁵ | −1,3·10⁻⁶ |
| AMI statique (0,5 s) | 0 | ≈ 0 |

Sans la correction, l'interface drainait aussi le sédiment des cellules
voisines (alpha min 0,003 à t = 2 s, contre 0,05 à 0,09 avec la correction).

## 6. Tutoriaux ajoutés (tutorialsDyM)

- `2DMixerAMI` : rotor à 1 tour/s dans une suspension (alpha = 0,1), plan
  vertical, maillage du tutoriel OpenFOAM `mixerVesselAMI2D`. Solveur de alpha
  PBiCGStab (PBiCG divergeait en parallèle avec la décomposition scotch).
  2 s en environ 2 min sur 4 processus.
- `3DSettlingCloudAMR` : nuage de sable (alpha = 0,3) qui sédimente dans une
  boîte fermée, théorie cinétique + k-ε, `dynamicRefineFvMesh` (3D hexaédrique
  uniquement, liste `correctFluxes` documentée). 0,5 s en environ 80 s sur
  4 processus.

## 7. Reste à faire

Voir `TODO_dynamicMesh.md`.
