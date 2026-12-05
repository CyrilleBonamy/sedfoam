 2D stirred suspension - rotating zone with AMI
 ============

A two-blade rotor (cellZone `rotor`, solid body rotation at 1 rev/s) stirs a
suspension (initial volume fraction 0.1) in a 2D vessel, in a vertical plane
(gravity along -y). The rotating and static regions are coupled by cyclicAMI
patches. The mesh is the one of the OpenFOAM tutorial
`incompressible/pimpleFoam/laminar/mixerVesselAMI2D`.

The flux correction after each mesh motion is enabled in system/fvSolution
(`correctPhi yes;`). The interpolation across the sliding AMI interface is not
exactly conservative, so the total sediment volume drifts slightly. The drift
grows with the time step and with the gradients of alpha.a across the
interface: about -0.4 % after 2 s (2 revolutions) with maxDeltaT = 2.5e-4
(system/controlDict). With a rotation of the whole mesh (no sliding at the
interface) the sediment volume is conserved.

Usage
-----

```bash
./Allrun
```
