"""Assemble the full unit lattices and finite checked Tate tables."""
import json
import re
from hashlib import sha256
from pathlib import Path
import subprocess

HERE=Path(__file__).resolve().parent
def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_text())


def write(path,data):
    temp=path.with_suffix(".tmp")
    temp.write_text(json.dumps(data,indent=2)+"\n")
    temp.replace(path)


def gp(a):
    return "["+",".join(map(str,a))+"]"


def matrix(cols):
    return "Mat(["+",".join(gp(col)+"~" for col in cols)+"])"


def layer(out,src,k,gp_program):
    degree=src["field_degree"]
    statements=[f"k={k}; degree={degree}; r={degree-1};",
                f"Q=Polrev({gp(src['field_polynomial'])});",
                f"eps={gp(['Mod(Polrev('+gp(x)+'),Q)' for x in src['fundamental_units']])};",
                f"tau_x=Mod(Polrev({gp(src['tau_on_primitive'])}),Q);",
                f"gamma_x=Mod(Polrev({gp(src['gamma_on_primitive'])}),Q);",
                f"sdata={gp(src['sqrt_coordinates'])}; tdata={gp(src['t_coordinates'])};",
                f"A={matrix(src['tau_free_columns'])}; a={gp(src['tau_sign_row'])};",
                f"L={matrix(src['l_free_columns'])}; V={matrix(src['v_hnf_exponent_columns'])};"]
    path=out/f"layer{k}.gp"
    path.write_text("\n".join(statements)+"\n"+(HERE/"full_lattice.gp").read_text())
    result=subprocess.run([gp_program,"-q","-f","-s","128M",path.name],cwd=out,
                          timeout=90,capture_output=True,check=False)
    log=out/f"layer{k}.stdout"
    err=out/f"layer{k}.stderr"
    log.write_bytes(result.stdout)
    err.write_bytes(result.stderr)
    lines=result.stdout.decode().splitlines()
    assert result.returncode==0 and lines[-1]=="EXACT_FULL_UNIT_NORM_LATTICE", (result.returncode,lines[-3:],err.read_text())
    assert all(re.fullmatch(r"  \*\*\*   Warning: new maximum stack size = [0-9]+ \([0-9.]+ Mbytes\)\.",line)
               for line in err.read_text().splitlines()),err.read_text()
    d={name.lower():json.loads(value) for name,value in (l.split("|",1) for l in lines[:-1])}
    mixed=d.pop("mixed")
    columns=("e_mod_pl_free_representative","w_free_exponents","sign","element_polynomial_coordinates",
             "ratio_free_exponents_in_v","ratio_sign","ratio_polynomial_coordinates",
             "norm_preserving_free_exponents","norm_preserving_sign",
             "norm_preserving_polynomial_coordinates","original_quadratic_norm_polynomial_coordinates")
    d["mixed_representatives"]=[dict(zip(columns,x,strict=True)) for x in mixed]
    d["u_minus_tau_direction"]="ratio u/tau(u)"
    assert d["e_mod_w_smith"]==src["l_mod_v_smith"]
    assert d["e_mod_p_l_smith"]==d["w_mod_p_v_smith"]==([] if k==0 else [2,2])
    assert d["indices"]==([27,1,1,27,27] if k==0 else [729,4,4,2916,729])

    assert d["omit_minus_one_smith"]==([2] if k==0 else [2,2,2])
    assert d["p_mod_rho_and_torsion_smith"]==([] if k==0 else [2,2])
    if k:
        assert d["rho_in_p_orbit_exponents_with_sign"][0]==[2,2,0]
        assert {tuple(x["w_free_exponents"]) for x in d["mixed_representatives"]}=={
            (0,0,0,81*a,81*b) for a in range(2) for b in range(2)}

    d.update(k=k,field_degree=degree,field_polynomial=src["field_polynomial"],
             tau_on_primitive=src["tau_on_primitive"],fundamental_units=src["fundamental_units"],
             torsion_generator=-1,torsion_in_each_full_subgroup=True,
             source_l_basis_match=d["l_free_columns"]==src["l_free_columns"],
             source_v_basis_match=d["v_free_columns"]==src["v_hnf_exponent_columns"],
             all_W_basis_and_mixed_ratios_verified_in_field=True,
             gp_input_sha256=sha(path),gp_stdout_sha256=sha(log),gp_stderr_sha256=sha(err))
    assert d["source_l_basis_match"] and d["source_v_basis_match"]
    write(out/f"layer{k}.json",d)
    print(f"k={k}, E/W={d['e_mod_w_smith']}, E/(PL)={d['e_mod_p_l_smith']}, W/(PV)={d['w_mod_p_v_smith']}",
          flush=True)
    return d


def all_tate(positive,negative):
    pp={(r["k"],r["n"]):r for r in positive["pairs"]}
    finite=[]
    for row in negative["pairs"]:
        k,n,d=(row[t] for t in ("k","n","d"))
        ext=3**d
        if (k,n) in pp:
            p=pp[k,n]
            assert p["extension_degree"]==ext and p["H0_positive"]==[] and p["H1_positive"]==[ext]
        h0=row["H0"]["invariant_factors"]
        h1=row["H1"]["invariant_factors"]
        finite.append({"k":k,"n":n,"d":d,"H0_full":h0,"H1_full":sorted(h1+[ext]),
                       "positive_H0":[],"positive_H1":[ext],"negative_H1":h1,
                       "herbrand_ratio_H0_over_H1":[1,ext],
                       "direct_positive_augmentation_check":(k,n) in pp})
    assert sum(x["direct_positive_augmentation_check"] for x in finite)==len(pp)==10
    assert all(x["positive_H1"]!=[] for x in finite)
    first=next(r for r in finite if r["k"]==0 and r["n"]==4)
    assert first["H0_full"]==[9] and first["H1_full"]==[3,3,81]
    return {"finite_rows":finite,"positive_prefix_pairs":len(pp),
            "arithmetic_formula":"H0(E_n)=H0(L_n); H1(E_n)=H1(L_n) plus C_(3^(n-k)).",
            "first_stable_norm_top_layer":"k+5 for every k",
            "stable_scope":"H0 and the negative part of H1 have stable types for fixed k from k+5. The positive H1 factor retains degree 3^(n-k).",
            "full_order_ratio":"|H0|/|H1|=3^-(n-k) for every k<n."}
