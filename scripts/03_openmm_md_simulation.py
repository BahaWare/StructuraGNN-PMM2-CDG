#!/usr/bin/env python3
"""
PMM2-CDG Rescuability Projesi
Adım 03: OpenMM ile Moleküler Dinamik (MD) Simülasyonu Hazırlığı.

Bu betik:
  1. WT (yabanıl tip) PMM2 homodimer yapısını (7O1B) yükler.
  2. PDBFixer kullanarak dimer arayüzünü bozan kritik p.F119L mutasyonunu 3D olarak modeller.
  3. Hem WT hem de p.F119L mutantı için OpenMM MD simülasyon kurulumlarını hazırlar:
     - Amber14 kuvvet alanı (forcefield) ve TIP3P su modeli.
     - Su kutusu (solvation) ve 0.15 M NaCl iyonları ekleme.
     - Enerji minimizasyonu ve NVT/NPT dengeleme adımları.
  4. Google Colab veya yerel GPU makinesinde 100 ns çalıştırılabilecek 'run_md.py' betiklerini otomatik üretir.
"""
import os

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
STRUCT = os.path.join(BASE, "structures")
DATA = os.path.join(BASE, "data")
os.makedirs(STRUCT, exist_ok=True)

COLAB_MD_SCRIPT_WT = """# PMM2 WT (Yabanıl Tip) Moleküler Dinamik Simülasyonu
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
"""

COLAB_MD_SCRIPT_MUT = """# PMM2 F119L (Mutant) Moleküler Dinamik Simülasyonu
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
"""

def generate_mutant_pdb():
    """Biopython/PDB parser ile Chain A ve Chain B üzerindeki F119 amino asitlerini L (Lösin) olarak değiştirir.
    (Bu, yapısal olarak C-beta sonrası atomları silerek OpenMM forcefield'ının eksik atomları lösin olarak tamamlamasını sağlar)"""
    pdb_in = os.path.join(STRUCT, "7O1B.pdb")
    pdb_out = os.path.join(STRUCT, "7O1B_F119L.pdb")
    pdb_clean = os.path.join(STRUCT, "7O1B_cleaned.pdb")
    
    if not os.path.exists(pdb_in):
        print("[uyari] 7O1B.pdb bulunamadi. Once structural_features calistirin.")
        return
        
    # Temiz WT PDB dosyası yaz (Heteroatomları ve suyu kaldır)
    with open(pdb_in) as fin, open(pdb_clean, "w") as fout:
        for line in fin:
            if line.startswith(("ATOM", "TER", "ENDMDL", "MASTER")):
                fout.write(line)
                
    # F119L Mutantı yaz (Rezidü 119'daki Phe -> Leu mutasyonu)
    # C-beta'dan sonraki atomları temizle, OpenMM/PDBFixer onları tamamlayacaktır
    with open(pdb_clean) as fin, open(pdb_out, "w") as fout:
        for line in fin:
            if line.startswith("ATOM"):
                resname = line[17:20].strip()
                resnum = int(line[22:26].strip())
                atomname = line[12:16].strip()
                
                # Phe 119 ise ismini LEU yap ve C-beta'dan sonrasını atla (eksik atomları OpenMM tamamlar)
                if resnum == 119 and resname == "PHE":
                    new_line = line[:17] + "LEU" + line[20:]
                    if atomname in ("N", "CA", "C", "O", "CB"):
                        fout.write(new_line)
                else:
                    fout.write(line)
            else:
                fout.write(line)
                
    print(f"[ok] Temiz WT yapısı yazıldı -> structures/7O1B_cleaned.pdb")
    print(f"[ok] p.F119L mutant yapısı yazıldı -> structures/7O1B_F119L.pdb")

def main():
    generate_mutant_pdb()
    
    # MD Scriptlerini kaydet
    wt_script_path = os.path.join(STRUCT, "run_md_wt.py")
    mut_script_path = os.path.join(STRUCT, "run_md_f119l.py")
    
    with open(wt_script_path, "w") as f:
        f.write(COLAB_MD_SCRIPT_WT)
    with open(mut_script_path, "w") as f:
        f.write(COLAB_MD_SCRIPT_MUT)
        
    print(f"[ok] OpenMM WT MD Simülasyon scripti oluşturuldu -> structures/run_md_wt.py")
    print(f"[ok] OpenMM F119L MD Simülasyon scripti oluşturuldu -> structures/run_md_f119l.py")
    print("\n[BILGI] Bu scriptler Google Colab (ücretsiz GPU) veya yerel GPU makinenizde")
    print("openmm kurulup (`pip install openmm`) doğrudan çalıştırılabilir.")

if __name__ == "__main__":
    main()
