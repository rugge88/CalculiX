#!/usr/bin/env python3
"""Lettura output CalculiX (.frd/.dat) ed esportazione in formati aperti.

Uso:
    nodes, elements, results = parse_frd("job.frd")
    frd_to_vtk("job.frd", "job.vtk")          # leggibile da ParaView/pyvista/...
    d = dat_disp_last("job.dat")              # {node: (u,v,w)} ultimo step

Formati aperti prodotti: .vtk (legacy ASCII, unstructured grid) e .csv.
"""
import re

VTK_CELL = {3: 5, 4: 9, 6: 22, 8: 23}  # n nodi -> vtk cell type
RES_KEYS = ("DISP", "STRESS", "STRAIN", "PEEQ", "RF", "ELSE")


def parse_frd(path):
    """Ritorna (nodes, elements, results).

    nodes:    {id: (x,y,z)}
    elements: [(id, [node ids])]
    results:  {label: {node_id: [valori]}}
    """
    with open(path) as f:
        lines = f.readlines()
    nodes, elements, results = {}, [], {}
    section = "nodes"          # 'nodes' | 'elems' | ('res', label)
    cur_elem = None
    res_pending = False        # dopo ' -4 LABEL' il prossimo ' -3' apre i dati
    for ln in lines:
        if ln.startswith(" -4") and any(k in ln for k in RES_KEYS):
            res_label = ln.split()[1]
            section = ("res", res_label)
            results.setdefault(res_label, {})
            res_pending = True
        elif ln.startswith(" -3"):
            if cur_elem:
                elements.append(cur_elem)
                cur_elem = None
            if not res_pending:
                section = "elems"
            res_pending = False
        elif ln.startswith(" 9999"):
            if cur_elem:
                elements.append(cur_elem)
                cur_elem = None
            section = None
        elif ln.startswith(" -1"):
            nid = int(ln[3:13])
            vals = [float(x) for x in re.findall(r"[-+]?\d+\.\d+E[-+]?\d+", ln[13:])]
            if section == "nodes":
                nodes[nid] = (vals[0], vals[1], vals[2])
            elif section == "elems":
                if cur_elem:
                    elements.append(cur_elem)
                cur_elem = (nid, [])
            elif isinstance(section, tuple):
                results[section[1]][nid] = vals
        elif ln.startswith(" -2"):
            if section == "elems" and cur_elem is not None:
                cur_elem[1].extend(int(x) for x in ln.split()[1:])
    if cur_elem:
        elements.append(cur_elem)
    return nodes, elements, results


def frd_to_vtk(frd_path, vtk_path, disp_label="DISP"):
    nodes, elements, results = parse_frd(frd_path)
    disp = results.get(disp_label, {})
    ids = sorted(nodes)
    idx = {nid: k for k, nid in enumerate(ids)}
    with open(vtk_path, "w") as f:
        f.write("# vtk DataFile Version 3.0\n")
        f.write("CalculiX export: %s\n" % frd_path)
        f.write("ASCII\nDATASET UNSTRUCTURED_GRID\n")
        f.write("POINTS %d float\n" % len(ids))
        for nid in ids:
            f.write("%.8E %.8E %.8E\n" % nodes[nid])
        f.write("CELLS %d %d\n" % (len(elements), sum(1 + len(e[1]) for e in elements)))
        for eid, conn in elements:
            f.write("%d" % len(conn) + "".join(" %d" % idx[c] for c in conn) + "\n")
        f.write("CELL_TYPES %d\n" % len(elements))
        for eid, conn in elements:
            f.write("%d\n" % VTK_CELL.get(len(conn), 9))
        if disp:
            f.write("POINT_DATA %d\nVECTORS DISP float\n" % len(ids))
            for nid in ids:
                d = disp.get(nid, [0.0] * 6)
                f.write("%.8E %.8E %.8E\n" % (d[0], d[1], d[2]))
    return len(ids), len(elements)


def dat_disp_last(dat_path):
    """Ultimo blocco 'displacements (vx,vy,vz)' del .dat -> {node: (u,v,w)}."""
    with open(dat_path) as f:
        txt = f.read()
    out = {}
    blocks = re.split(r"displacements \((?:vx,vy,vz|v\(i\),i=1\.\.ndof)\)", txt)
    for line in blocks[-1].splitlines():
        p = line.split()
        if len(p) >= 4:
            try:
                out[int(p[0])] = (float(p[1]), float(p[2]), float(p[3]))
            except ValueError:
                pass
    return out
