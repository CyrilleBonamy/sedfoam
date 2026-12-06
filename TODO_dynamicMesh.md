# TODO – maillages dynamiques dans sedFoam_rbgh (branche fix/review-bugs)

Récapitulatif complet de la session : `RECAP_dynamicMesh.md`.

## Flux AMI cohérents (commits e519796, e3b43b0) – fait

- [x] Intégration dans le solveur (`solver/consistentAMIFlux.H`, `moveMesh.H`,
      `pU/pEqn.H`, `pUf/pEqn.H`, switch PIMPLE `consistentAMIFlux`)
- [x] Compilation de `sedFoam_rbgh` et `sedFoam_rbgh_v2`
- [x] Commit
- [x] Non-régression statique : 8 cas identiques bit à bit à la référence
      (commit ef0a8f9 recompilé avec ses propres bibliothèques)
- [x] Tutoriel 2DMixerAMI tel que livré (MPI 4 procs, maxDeltaT 2,5e-4) :
      dérive de alpha moyen −4e-6 sur 2 s (au lieu de −4,4e-3),
      erreur de continuité cumulée −2,8e-8 (au lieu de 3,7e-3)
- [x] Même cas en série, dt fixe 2,5e-4 : dérive < 1e-6, continuité −6,9e-9
- [x] maxDeltaT = 1e-3 : dérive +4e-5, mais solution sensiblement différente
      (alpha min 0,007 contre 0,05–0,09) : maxDeltaT laissé à 2,5e-4
- [x] Cas AMI statique (sans dynamicMeshDict) : tourne, masse conservée
- [x] `consistentAMIFlux no` redonne l'ancien comportement (−0,44 %)
- [x] README de 2DMixerAMI et doc/tutorials_DyM.doc mis à jour
- [x] Récapitulatif de la session (`RECAP_dynamicMesh.md`)

## Reste à faire

- [x] FallingSphereMorphing complet (0,7 s, 16 procs, environ 3 h 50) :
      superposé à la figure de référence de l'ancien solveur
      (doc/images/FallingSphereSimpleMorph.png), écart d'environ 1 %
      (v(0,7 s) = −0,0370 contre ≈ −0,0375 m/s ; z/D = −1,425 contre ≈ −1,435).
      Figure : `sedfoam_runs/Py/Figures/FallingSphereSimple.png`
- [ ] FallingSphereOverset complet : NON VALIDÉ
      - run 1 (code commité, hierarchical 16) : solution physique
        (vz ≈ −0,030 m/s à 0,42 s) mais mort à t = 0,4233 s sur corruption
        mémoire (malloc, polyMeshTetDecomposition) → bug de
        massFluxInterpolation (interpolatedFaces.H) en parallèle
      - run 2 (réécriture de interpolatedFaces.H via le stencil overset,
        32 procs) : solution FAUSSE dès le début (vz = −0,11 m/s à 0,15 s,
        puis vitesses de 0,5 m/s dans toutes les directions, dt effondré
        à 1,8e-7) ; arrêté le 6/12 à 22h10
- [ ] massFluxInterpolation en parallèle : NON CORRIGÉ
      - cause : interpolatedFaces.H construit des fvMeshSubset par zone et
        utilise interpolationCellPoint à chaque correcteur ; en parallèle
        cela plante (scotch : dès le 1er pas, y compris avec l'ancien
        overSedDymFoam) ou corrompt la mémoire (hierarchical : à 0,42 s)
      - tentative (réécriture via les donneurs du stencil overset) :
        ne plante plus (scotch 8/16 OK) mais donne une solution fausse ;
        retirée du dépôt, binaire réinstallé dans l'état commité ;
        patch conservé dans
        `sedfoam_runs/interpolatedFaces_stencil_WIP.patch`
      - pistes : vérifier l'indexation des donneurs (cellStencil /
        cellInterpolationMap, slots locaux vs distants) et le signe de la
        correction normale sur un cas série court en comparant avec
        l'ancienne version (qui fonctionne en série) ; à défaut, désactiver
        massFluxInterpolation dans les tutoriaux overset (à valider sur un
        run complet) ou documenter « série ou hierarchical, sans garantie »
- [ ] La bibliothèque sixDoFRigidBodyMotionSedFoam n'écrit pas l'état du
      corps rigide dans les dossiers de temps : la reprise d'un calcul
      (startFrom latestTime) repart de l'état initial du corps (préexistant)
- [ ] 2DRotor, 2DOscillatoryDisk, 2DAxisymmetricMovingPlate, Rotor3D,
      *Suspension*, RestingSphere* : à relancer ensuite
- [ ] Surveiller la vitesse latérale de la sphère en overset (≈ 1e-7 m/s
      contre 3e-9 avec l'ancien solveur, après 100 pas)
- [x] TurbulenceModels : `Sp(fvc::div(phi))` → `Sp(divU, ...)` (flux absolu)
      dans les modèles RAS diphasiques (commit bf64dd4) ; non-régression
      identique bit à bit, tutoriel 3DSettlingCloudAMR OK
- [ ] Option : correction explicite du flux de alpha sur les faces AMI pour
      une conservation exacte (le reste actuel est du second ordre, ~1e-6)
- [x] Binaire obsolète `overSedDymFoam_rbgh` supprimé de `$FOAM_USER_APPBIN`
- [x] `tutorials/RAS/1DSheetFlow*/system/controlDict` (endTime 250) commités
- [ ] Pousser la branche / ouvrir une PR (pas maintenant)
