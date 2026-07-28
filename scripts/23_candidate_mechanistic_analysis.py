#!/usr/bin/env python3
"""Atomistic, network, and elastic-network analysis for locked PMM2 candidates."""
import importlib.util
import json
import os

import numpy as np
import pandas as pd
import networkx as nx
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from Bio.PDB import PDBParser

BASE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PDB=os.path.join(BASE,"structures","7O1B.pdb");RES=os.path.join(BASE,"results")
CANDIDATES={"p.D12H":(12,"D","H"),"p.I220V":(220,"I","V")}
CATALYTIC_REGION={12,15,18,20,21,208,209,216,217}


def load_bio():
    path=os.path.join(BASE,"scripts","07_biophysical_features.py")
    spec=importlib.util.spec_from_file_location("bio",path);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
    return m


def percentile(values,x,high=True):
    values=np.asarray(values,float)
    return float(np.mean(values<=x) if high else np.mean(values>=x))


def atom_distance(res1,res2):
    return min(float(a-b) for a in res1 for b in res2 if a.element!="H" and b.element!="H")


def residue_graph(model):
    residues=[]
    for chain in model:
        for r in chain:
            if r.id[0]==" " and "CA" in r:
                residues.append((chain.id,r.id[1],r))
    coords=np.array([r["CA"].coord for _,_,r in residues])
    graph=nx.Graph()
    for i,(c,p,r) in enumerate(residues):graph.add_node((c,p),resname=r.resname,index=i)
    for i in range(len(residues)):
        distances=np.linalg.norm(coords[i+1:]-coords[i],axis=1)
        for off in np.flatnonzero(distances<=8.0):
            j=i+1+off;graph.add_edge((residues[i][0],residues[i][1]),(residues[j][0],residues[j][1]),distance=float(distances[off]))
    return graph,residues,coords


def elastic_mobility(chain):
    residues=[r for r in chain if r.id[0]==" " and "CA" in r]
    coords=np.array([r["CA"].coord for r in residues],float);n=len(residues);h=np.zeros((3*n,3*n))
    for i in range(n):
        for j in range(i+1,n):
            d=coords[j]-coords[i];dist=np.linalg.norm(d)
            if dist<=13.0 and dist>0:
                block=-np.outer(d,d)/(dist*dist)
                h[3*i:3*i+3,3*j:3*j+3]=block;h[3*j:3*j+3,3*i:3*i+3]=block
                h[3*i:3*i+3,3*i:3*i+3]-=block;h[3*j:3*j+3,3*j:3*j+3]-=block
    vals,vecs=np.linalg.eigh(h);mask=vals>1e-6;vals=vals[mask][:20];vecs=vecs[:,mask][:,:20]
    mobility=np.zeros(n)
    for k,val in enumerate(vals):
        mode=vecs[:,k].reshape(n,3);mobility+=(mode*mode).sum(axis=1)/val
    mobility/=mobility.mean()
    return {r.id[1]:float(m) for r,m in zip(residues,mobility)}


def main():
    bio=load_bio();structure=PDBParser(QUIET=True).get_structure("pmm2",PDB);model=structure[0];chain=model["A"]
    graph,residues,coords=residue_graph(model)
    between=nx.betweenness_centrality(graph,normalized=True);close=nx.closeness_centrality(graph)
    mobility=elastic_mobility(chain)
    all_b=np.array([between[n] for n in graph]);all_c=np.array([close[n] for n in graph]);all_m=np.array(list(mobility.values()))
    mg=[r for r in chain if r.resname=="MG"];g16=[r for r in chain if r.resname=="G16"][0]
    rows=[];contact_rows=[];cards=[]
    for variant,(pos,wt,mut) in CANDIDATES.items():
        r=chain[(" ",pos," ")];node=("A",pos)
        contacts=[]
        for ch,p,other in residues:
            if ch=="A" and p==pos:continue
            d=atom_distance(r,other)
            if d<=4.5:contacts.append((ch,p,other.resname,d))
        mg_dist=min(atom_distance(r,x) for x in mg);lig_dist=atom_distance(r,g16)
        paths=[]
        for target in sorted(CATALYTIC_REGION-{pos}):
            t=("A",target)
            if t in graph:
                path=nx.shortest_path(graph,node,t);paths.append((target,len(path)-1,"-".join(f"{c}{p}" for c,p in path)))
        nearest_path=min(paths,key=lambda x:x[1])
        b=between[node];c=close[node];mob=mobility[pos]
        row={"variant":variant,"position":pos,"wt":wt,"mut":mut,"mg_min_distance_A":round(mg_dist,3),
             "g16_min_distance_A":round(lig_dist,3),"local_contact_count":len(contacts),
             "betweenness":b,"betweenness_percentile":percentile(all_b,b),
             "closeness":c,"closeness_percentile":percentile(all_c,c),
             "anm_relative_mobility":mob,"mobility_percentile":percentile(all_m,mob),
             "nearest_catalytic_residue":nearest_path[0],"network_steps_to_catalytic":nearest_path[1],
             "grantham":bio.grantham_distance(wt,mut),"charge_delta":bio.get_charge(mut)-bio.get_charge(wt),
             "volume_delta":round(bio.VOLUMES[mut]-bio.VOLUMES[wt],2)}
        rows.append(row)
        for ch,p,name,d in sorted(contacts,key=lambda x:x[3]):
            contact_rows.append({"variant":variant,"contact_chain":ch,"contact_position":p,"contact_resname":name,"min_heavy_atom_distance_A":round(d,3)})
        cards.append(f"""# {variant} Digital Mechanism Card

## Locked hypothesis

Primary mechanism: **catalysis defect**.

## Structural evidence

- Minimum Mg distance: **{mg_dist:.2f} A**
- Minimum glucose-1,6-bisphosphate distance: **{lig_dist:.2f} A**
- Local heavy-atom contacts: **{len(contacts)}**
- Contact-network betweenness percentile: **{percentile(all_b,b):.1%}**
- Elastic-network mobility percentile: **{percentile(all_m,mob):.1%}**
- Nearest catalytic-region residue in the contact graph: **{nearest_path[0]}**, {nearest_path[1]} network step(s)
- Grantham change: **{bio.grantham_distance(wt,mut):.2f}**
- Charge delta: **{bio.get_charge(mut)-bio.get_charge(wt):+.1f}**
- Side-chain volume delta: **{bio.VOLUMES[mut]-bio.VOLUMES[wt]:+.1f}**

## Closest local contacts

{chr(10).join(f"- {ch}:{p} {name}, {d:.2f} A" for ch,p,name,d in sorted(contacts,key=lambda x:x[3])[:10])}

## Falsification criterion

The catalytic hypothesis is weakened if soluble protein, oligomeric state, and thermal stability are strongly impaired before catalytic activity is considered, or if Compound VIII restores activity proportionally to stabilizable folding/dimerization controls. It is supported if catalytic activity is disproportionately low despite retained soluble protein and is not comparably rescued by stabilization.
""")
    metrics=pd.DataFrame(rows);metrics.to_csv(os.path.join(RES,"locked_candidate_mechanistic_metrics.csv"),index=False)
    pd.DataFrame(contact_rows).to_csv(os.path.join(RES,"locked_candidate_local_contacts.csv"),index=False)
    for text,(variant,_) in zip(cards,CANDIDATES.items()):
        with open(os.path.join(RES,f"{variant.replace('.','_')}_mechanism_card.md"),"w",encoding="utf-8") as f:f.write(text)

    fig,axes=plt.subplots(1,2,figsize=(12,5))
    labels=["Mg proximity","G16P proximity","Betweenness","Closeness","Rigidity"]
    angles=np.linspace(0,2*np.pi,len(labels),endpoint=False).tolist();angles+=angles[:1]
    for _,r in metrics.iterrows():
        vals=[1-min(r.mg_min_distance_A/20,1),1-min(r.g16_min_distance_A/25,1),
              r.betweenness_percentile,r.closeness_percentile,1-r.mobility_percentile];vals+=vals[:1]
        axes[0].plot(angles,vals,label=r.variant,linewidth=2);axes[0].fill(angles,vals,alpha=.12)
    axes[0].set_xticks(angles[:-1],labels);axes[0].set_ylim(0,1);axes[0].set_title("Mechanistic structural profile");axes[0].legend()
    colors={"p.D12H":"#d95f02","p.I220V":"#1b9e77"}
    pos=nx.spring_layout(graph.subgraph(set().union(*[set(nx.single_source_shortest_path_length(graph,("A",p),cutoff=2)) for p,_,_ in CANDIDATES.values()])),seed=42)
    sub=graph.subgraph(pos.keys())
    nx.draw_networkx_edges(sub,pos,ax=axes[1],alpha=.25,width=.8)
    nx.draw_networkx_nodes(sub,pos,ax=axes[1],node_size=45,node_color="#b8c4ce")
    for variant,(p,_,_) in CANDIDATES.items():nx.draw_networkx_nodes(sub,pos,nodelist=[("A",p)],node_size=180,node_color=colors[variant],ax=axes[1],label=variant)
    axes[1].set_title("Two-step residue contact neighborhoods");axes[1].axis("off");axes[1].legend()
    fig.suptitle("Locked PMM2 candidate mechanistic analysis",fontweight="bold");fig.tight_layout()
    fig.savefig(os.path.join(RES,"locked_candidate_mechanistic_analysis.png"),dpi=180);plt.close(fig)

    summary={"candidates":list(CANDIDATES),"structure":"PDB 7O1B chain A","contact_cutoff_A":4.5,
             "network_CA_cutoff_A":8.0,"anm_cutoff_A":13.0,"anm_modes":20,
             "claim_boundary":"Mechanistic structural support, not experimental proof."}
    with open(os.path.join(RES,"locked_candidate_mechanistic_summary.json"),"w",encoding="utf-8") as f:json.dump(summary,f,indent=2)
    print(metrics.to_string(index=False));print(json.dumps(summary,indent=2))

if __name__=="__main__":main()
