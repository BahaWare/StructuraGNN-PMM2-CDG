# PMM2 F119L (Mutant) Moleküler Dinamik Simülasyonu
import os
import openmm as mm
import openmm.app as app
from openmm import unit

# 1. Dosya yolları ve Parametreler
pdb_path = "7O1B_F119L.pdb"
temperature = 310.15 * unit.kelvin  # 37 C (insan vücut sıcaklığı)
pressure = 1.0 * unit.atmospheres
time_step = 2.0 * unit.femtoseconds
total_steps = 50000000  # 100 ns
report_interval = 50000  # Her 100 ps'de bir snapshot

print("[..] Mutant PDB yapisi yukleniyor...")
pdb = app.PDBFile(pdb_path)

forcefield = app.ForceField('amber14-all.xml', 'amber14/tip3pf.xml')

print("[..] Su kutusu ve 0.15 M NaCl ekleniyor...")
modeller = app.Modeller(pdb.topology, pdb.positions)
modeller.addSolvent(forcefield, padding=1.0*unit.nanometers, ionicStrength=0.15*unit.molar)

print("[..] OpenMM Sistemi olusturuluyor...")
system = forcefield.createSystem(modeller.topology, nonbondedMethod=app.PME,
                                 nonbondedCutoff=1.0*unit.nanometers,
                                 constraints=app.HBonds, rigidWater=True)

system.addForce(mm.MonteCarloBarostat(pressure, temperature))
integrator = mm.LangevinMiddleIntegrator(temperature, 1.0/unit.picoseconds, time_step)
simulation = app.Simulation(modeller.topology, system, integrator)
simulation.context.setPositions(modeller.positions)

print("[..] Enerji minimizasyonu yapiliyor...")
simulation.minimizeEnergy(maxIterations=1000)
min_positions = simulation.context.getState(getPositions=True).getPositions()
app.PDBFile.writeFile(modeller.topology, min_positions, open("7O1B_F119L_minimized.pdb", "w"))

print("[..] NVT ve NPT dengeleme basliyor (100 ps)...")
simulation.step(50000)

print("[..] 100 ns Uretim MD Simülasyonu basliyor...")
simulation.reporters.append(app.DCDReporter('pmm2_mut_production.dcd', report_interval))
simulation.reporters.append(app.StateDataReporter('pmm2_mut_log.csv', report_interval, step=True,
                                                potentialEnergy=True, temperature=True, density=True, speed=True))

simulation.step(total_steps)
print("[ok] Simülasyon tamamlandi! pmm2_mut_production.dcd ve pmm2_mut_log.csv kaydedildi.")
