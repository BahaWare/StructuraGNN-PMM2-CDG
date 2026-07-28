# PMM2 WT (Yabanıl Tip) Moleküler Dinamik Simülasyonu
import os
import openmm as mm
import openmm.app as app
from openmm import unit

# 1. Dosya yolları ve Parametreler
pdb_path = "7O1B_cleaned.pdb"
temperature = 310.15 * unit.kelvin  # 37 C (insan vücut sıcaklığı)
pressure = 1.0 * unit.atmospheres
time_step = 2.0 * unit.femtoseconds
total_steps = 50000000  # 100 ns simülasyon (100 * 10^6 fs / 2 fs = 5 * 10^7 step)
report_interval = 50000  # Her 100 ps'de bir snapshot kaydet (50000 * 2 fs = 100 ps = 0.1 ns)

print("[..] WT PDB yapisi yukleniyor...")
pdb = app.PDBFile(pdb_path)

# 2. Kuvvet Alanı (Amber14 + TIP3P Su)
forcefield = app.ForceField('amber14-all.xml', 'amber14/tip3pf.xml')

# 3. Su kutusu ve iyonların eklenmesi
print("[..] Su kutusu ve 0.15 M NaCl ekleniyor...")
modeller = app.Modeller(pdb.topology, pdb.positions)
modeller.addSolvent(forcefield, padding=1.0*unit.nanometers, ionicStrength=0.15*unit.molar)

# 4. Sistemin kurulması
print("[..] OpenMM Sistemi olusturuluyor...")
system = forcefield.createSystem(modeller.topology, nonbondedMethod=app.PME,
                                 nonbondedCutoff=1.0*unit.nanometers,
                                 constraints=app.HBonds, rigidWater=True)

# Barostat (Basınç kontrolü için - NPT topluluğu)
system.addForce(mm.MonteCarloBarostat(pressure, temperature))

# Integrator (Zaman adımı entegratörü - Langevin termostatı ile NVT/NPT sıcaklık kontrolü)
integrator = mm.LangevinMiddleIntegrator(temperature, 1.0/unit.picoseconds, time_step)

# Simülasyon objesi
simulation = app.Simulation(modeller.topology, system, integrator)
simulation.context.setPositions(modeller.positions)

# 5. Enerji Minimizasyonu (Sistemdeki çakışmaları gidermek için)
print("[..] Enerji minimizasyonu yapiliyor...")
simulation.minimizeEnergy(maxIterations=1000)
min_positions = simulation.context.getState(getPositions=True).getPositions()
app.PDBFile.writeFile(modeller.topology, min_positions, open("7O1B_minimized.pdb", "w"))

# 6. Dengeleme (Equilibration)
print("[..] NVT ve NPT dengeleme basliyor (100 ps)...")
simulation.step(50000)  # 100 ps ısınma/dengeleme

# 7. Üretim Simülasyonu (Production Run - 100 ns)
print("[..] 100 ns Uretim MD Simülasyonu basliyor...")
# Trajektör (DCD) ve Log (CSV) kaydedicileri ekle
simulation.reporters.append(app.DCDReporter('pmm2_wt_production.dcd', report_interval))
simulation.reporters.append(app.StateDataReporter('pmm2_wt_log.csv', report_interval, step=True,
                                                potentialEnergy=True, temperature=True, density=True, speed=True))

# Koş
simulation.step(total_steps)
print("[ok] Simülasyon tamamlandi! pmm2_wt_production.dcd ve pmm2_wt_log.csv kaydedildi.")
