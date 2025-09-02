print(" ")
print("*****************************************")
print(
    "Welcome! EHPath is able to analyze and rank electron/hole hopping pathways between an electron/hole donor and an electron/hole acceptor according to the overall mean residence time."
)
print("*****************************************")
print(" ")

# get input file names
# donor_name=input('Please enter the name of donor file (eg: donor.csv): ')
# bridge_name=input('Please enter the name of bridge file, (eg: bridge.csv):  ')
# acceptor_name=input('Please enter the name of acceptor file, (eg: acceptor.csv): ')
# donor_num=int(input('Please enter residue number of donor: '))
# cutoff_num=int(input('Please enter cutoff_num (cutoff_num + 1 = maximum number of nodes in the pathway, Warning: A larger cutoff_num will cost more memory and leads to longer computation time): '))
# total_paths=int(input('Please specify the number of pathways to be printed: '))
# type_da=input('Please enter the type of donor/acceptor (electron or hole): ')
# alpha_reorg=int(input('Please specify the value for α: '))
replace = input('5-HTP or PHE: ')
a = int(input('Enter HTP Acceptor Resi: '))
# donor_name = "donor_W96_5HTP.csv"  #'donor_5vg3_1407' is another option
# bridge_name = "TRPTYR_bridge.csv"
# acceptor_name = "acceptor_W96_5HTP.csv"
donor_name = "donors/donor_MN_410.csv"

if replace == '5-HTP':
    bridge_name = f"bridges/5vg3_dimer_bridge_{a}A.csv"
    acceptor_name = f"acceptors/acceptor_W{a}_5HTP.csv"

if replace == 'PHE':
    bridge_name = f"bridges/5vg3_dimer_bridge_{a}A_PHE.csv"
    acceptor_name = "acceptors/acceptor_5vg3_1408.csv"


if a == -1:
    # control
    bridge_name = "bridges/5vg3_dimer_bridge.csv"
    acceptor_name = "acceptors/acceptor_5vg3_1408.csv"

donor_num = 410  # 410 is another option
cutoff_num = int(
    input(
        "Please enter cutoff_num (cutoff_num + 1 = maximum number of nodes in the pathway, Warning: A larger cutoff_num will cost more memory and leads to longer computation time): "
    )
)
total_paths = int(input("Please specify the number of pathways to be printed: "))
type_da = "hole"
alpha_reorg = int(input("Please specify the value for α: "))
print(" ")
print("Start calculation........")
import pandas as pd
import networkx as nx
import csv
import os

acceptors = pd.read_csv(
    acceptor_name,
    names=[
        "atom",
        "atomnumber",
        "atomtype",
        "residuetype",
        "chain",
        "residue or node number",
        "x",
        "y",
        "z",
        "a",
        "b",
        "c",
    ],
)
donor = pd.read_csv(
    donor_name,
    names=[
        "atom",
        "atomnumber",
        "atomtype",
        "residuetype",
        "chain",
        "residue or node number",
        "x",
        "y",
        "z",
        "a",
        "b",
        "c",
    ],
)
bridges = pd.read_csv(
    bridge_name,
    names=[
        "atom",
        "atomnumber",
        "atomtype",
        "residuetype",
        "chain",
        "residue or node number",
        "x",
        "y",
        "z",
        "a",
        "b",
        "c",
    ],
)

##############Section for truncating redox groups##############
###Charge Acceptors###
###Charge Donors###
###Bridging Sites###
# Truncated Tyr, Met, Trp
bridges = bridges[
    ~(
        bridges["atomtype"].isin(["N", "CA", "C", "O", "CB"])
        & (bridges["residuetype"].isin(["TYR", "MET", "TPP", "TRP", "HTP", "PHE"]))
    )
]
# Truncated Cys
bridges = bridges[
    ~(
        bridges["atomtype"].isin(["N", "CA", "C", "O"])
        & (bridges["residuetype"].isin(["CYS"]))
    )
]


##############Section for defining redox groups and their associated charge transfer parameters##############
# self.Lamb is equal to one-half of the self-exchange reorganization energies, self.E is the oxidation potential, while self.r is the effective radius.
class node(object):
    def __init__(self, nodeNum, Coords, Residuetype, AtomQuant):
        self.nodeNum = nodeNum
        self.Coords = Coords
        self.Residuetype = Residuetype
        if self.Residuetype == "MND":
            self.Lamb = 0.36  # use 0.36 (or 0.9555) for experimental (theoretical) inner-sphere reorganization energy for Mn(II)/(III) self-exchange, outer-sphere included in formula
            self.E = 1.10
            self.r = 1  # fictitious radius
        if self.Residuetype == "MNA":
            self.Lamb = 0.36
            self.E = 0.8
            self.r = 1  # fictitious radius
        if self.Residuetype == "CYS":
            self.Lamb = 1.27
            self.E = 0.92
            self.r = 1  # fictitious radius
        if self.Residuetype == "MET":
            self.Lamb = 1.08
            self.E = 1.66
            self.r = 1
        if self.Residuetype == "TYR":
            self.Lamb = 1.02
            self.E = 0.96
            self.r = 1
        if self.Residuetype == "TRP":
            self.Lamb = 0.95
            self.E = 1.00
            self.r = 1
        if self.Residuetype == "TPP":
            self.Lamb = 0.95
            self.E = 0.90
            self.r = 1
        if self.Residuetype == "HTP":
            self.Lamb = 0.95
            self.E = 0.20
            self.r = 1
        if self.Residuetype == "PHE":
            self.Lamb = 0.95
            self.E = 0.05
            self.r = 1
        self.AtomQuant = AtomQuant


##############Section for constructing the directed graph and the associated nodes##############
G = nx.DiGraph()

donor_list = list(donor["residue or node number"].unique())
acceptor_list = list(acceptors["residue or node number"].unique())
bridge_list = list(bridges["residue or node number"].unique())
nodes = []

for e in donor_list:
    nodes.append(
        node(
            e,
            donor[donor["residue or node number"] == e][["x", "y", "z"]],
            max(donor[donor["residue or node number"] == e]["residuetype"]),
            len(donor[donor["residue or node number"] == e]),
        )
    )

for e in bridge_list:
    nodes.append(
        node(
            e,
            bridges[bridges["residue or node number"] == e][["x", "y", "z"]],
            max(bridges[bridges["residue or node number"] == e]["residuetype"]),
            len(bridges[bridges["residue or node number"] == e]),
        )
    )

for e in acceptor_list:
    nodes.append(
        node(
            e,
            acceptors[acceptors["residue or node number"] == e][["x", "y", "z"]],
            max(acceptors[acceptors["residue or node number"] == e]["residuetype"]),
            len(acceptors[acceptors["residue or node number"] == e]),
        )
    )
for e in nodes:
    G.add_node(e.nodeNum)


##############Calculation of geometric center-to-center distance and shortest distance between two redox groups##############
def calculate_distance(a, b):
    return ((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2) ** 0.5


def get_distances(coordinate_a, coordinate_b):
    ax = list(coordinate_a["x"])
    ay = list(coordinate_a["y"])
    az = list(coordinate_a["z"])
    acoord = [(ax[i], ay[i], az[i]) for i in range(len(ax))]

    bx = list(coordinate_b["x"])
    by = list(coordinate_b["y"])
    bz = list(coordinate_b["z"])
    bcoord = [(bx[i], by[i], bz[i]) for i in range(len(bx))]

    mean_distance = calculate_distance(
        (np.mean(ax), np.mean(ay), np.mean(az)), (np.mean(bx), np.mean(by), np.mean(bz))
    )

    all_combine = [[x, y] for x in acoord for y in bcoord]
    all_distance = []
    for e in all_combine:
        all_distance.append(calculate_distance(e[0], e[1]))
    shortest_distance = min(all_distance)
    return mean_distance, shortest_distance


import numpy as np


def smallK(source, target):
    source_node = [e for e in nodes if e.nodeNum == source][0]
    target_node = [e for e in nodes if e.nodeNum == target][0]
    mean_distance, shortest_distance = get_distances(
        source_node.Coords, target_node.Coords
    )

    ##############Section for defining interactions (i.e. Marcus parameters and rates) between two nodes (i.e. redox groups) in any hopping pathway##############
    ##############Donor-Bridge##############

    flag = -1

    # Compute Marcus parameters between the electron donor node (MN 410) and a bridge node (amino acid) for the forward HT step.
    if (
        type_da == "hole"
        and (source_node.nodeNum in donor_list and source_node.Residuetype in ["MND"])
        and (
            target_node.nodeNum in bridge_list
            and target_node.Residuetype in ["CYS", "MET", "TRP", "TPP", "TYR", "HTP", "PHE"]
        )
    ):
        flag = 0
        Lambda = (
            source_node.Lamb / 27.2114
            + 0.5 * (1 / 2.2 - 1 / 4) * (1 / 2.177 - 1 / mean_distance) * (1 / 1.889726)
        ) + (
            target_node.Lamb / 27.2114
            + 0.5
            * (1 / 2.2 - 1 / 4)
            * (mean_distance - 12.8)
            / (mean_distance * 12.8)
            / 1.889726
        )
        Lambda = 0.8 + alpha_reorg * (Lambda * 27.2114 - 0.8)
        deltaG = target_node.E - source_node.E
        # deltaG=source_node.E-target_node.E
        VBB = (
            2.7
            / (target_node.AtomQuant * target_node.AtomQuant) ** 0.5
            * np.exp(-0.72 * shortest_distance)
        )
        VDD = 2.15468 * np.exp(-1.178 * shortest_distance)
        VIF = (VDD * VBB) ** 0.5

    # Compute Marcus parameters between the electron donor node (MN 410) and a bridge node (amino acid) for the backward HT step.
    if (
        type_da == "hole"
        and (
            source_node.nodeNum in bridge_list
            and source_node.Residuetype in ["CYS", "MET", "TRP", "TPP", "TYR", "HTP", "PHE"]
        )
        and (target_node.nodeNum in donor_list and target_node.Residuetype in ["MND"])
    ):
        flag = 1
        Lambda = (
            target_node.Lamb / 27.2114
            + 0.5 * (1 / 2.2 - 1 / 4) * (1 / 2.177 - 1 / mean_distance) * (1 / 1.889726)
        ) + (
            source_node.Lamb / 27.2114
            + 0.5
            * (1 / 2.2 - 1 / 4)
            * (mean_distance - 12.8)
            / (mean_distance * 12.8)
            / 1.889726
        )
        Lambda = 0.8 + alpha_reorg * (Lambda * 27.2114 - 0.8)
        deltaG = target_node.E - source_node.E
        # deltaG=source_node.E-target_node.E
        VBB = (
            2.7
            / (source_node.AtomQuant * source_node.AtomQuant) ** 0.5
            * np.exp(-0.72 * shortest_distance)
        )
        VDD = 2.15468 * np.exp(-1.178 * shortest_distance)
        VIF = (VDD * VBB) ** 0.5

    ##############Bridge-Acceptor##############

    # Compute Marcus parameters between a bridge node (amino acid) and the terminal electron acceptor node (Mn 408) for the forward HT step. In our kinetic model, we assume that there is no backward HT step from the terminal hole acceptor.
    if (
        type_da == "hole"
        and (
            source_node.nodeNum in bridge_list
            and source_node.Residuetype in ["CYS", "MET", "TRP", "TPP", "TYR", "HTP", "PHE"]
        )
        and (
            target_node.nodeNum in acceptor_list and target_node.Residuetype in ["MNA", "HTP"]
        )
    ):
        flag = 2
        Lambda = (
            target_node.Lamb / 27.2114
            + 0.5 * (1 / 2.2 - 1 / 4) * (1 / 2.177 - 1 / mean_distance) * (1 / 1.889726)
        ) + (
            source_node.Lamb / 27.2114
            + 0.5
            * (1 / 2.2 - 1 / 4)
            * (mean_distance - 12.8)
            / (mean_distance * 12.8)
            / 1.889726
        )
        Lambda = 0.8 + alpha_reorg * (Lambda * 27.2114 - 0.8)
        deltaG = target_node.E - source_node.E
        # deltaG=source_node.E-target_node.E
        VAA = (
            2.7
            / (source_node.AtomQuant * target_node.AtomQuant) ** 0.5
            * np.exp(-0.72 * shortest_distance)
        )
        VDD = 2.15468 * np.exp(-1.178 * shortest_distance)
        VIF = (VDD * VAA) ** 0.5

    ##############Donor-Acceptor##############

    # Compute Marcus parameters between the electron donor node (Mn 410) and the electron acceptor node (Mn 408) for the forward HT step.
    if (
        type_da == "hole"
        and (source_node.nodeNum in donor_list and source_node.Residuetype in ["MND"])
        and (
            target_node.nodeNum in acceptor_list and target_node.Residuetype in ["MNA", "HTP"]
        )
    ):
        flag = 3
        Lambda = 2 * (
            source_node.Lamb / 27.2114
            + 0.5 * (1 / 2.2 - 1 / 4) * (1 / 2.177 - 1 / mean_distance) * (1 / 1.889726)
        )
        Lambda = 0.8 + alpha_reorg * (Lambda * 27.2114 - 0.8)
        deltaG = target_node.E - source_node.E
        # deltaG=source_node.E-target_node.E
        VIF = 2.15468 * np.exp(-1.178 * shortest_distance)

    ##############Bridge-Bridge##############

    if (
        type_da == "hole"
        and (
            source_node.nodeNum in bridge_list
            and source_node.Residuetype in ["CYS", "MET", "TRP", "TPP", "TYR", "HTP", "PHE"]
        )
        and (
            target_node.nodeNum in bridge_list
            and target_node.Residuetype in ["CYS", "MET", "TRP", "TPP", "TYR", "HTP", "PHE"]
        )
    ):
        flag = 4
        Lambda = (source_node.Lamb + target_node.Lamb) / 27.2114 + (1 / 2.2 - 1 / 4) * (
            mean_distance - 12.8
        ) / (mean_distance * 12.8) / 1.889726
        Lambda = 0.8 + alpha_reorg * (Lambda * 27.2114 - 0.8)
        deltaG = target_node.E - source_node.E
        # deltaG=source_node.E-target_node.E
        VIF = (
            2.7
            / (source_node.AtomQuant * target_node.AtomQuant) ** 0.5
            * np.exp(-0.72 * shortest_distance)
        )
        # print(f"VIF: {VIF}, Lambda: {Lambda}, deltaG: {deltaG}, mean_distance: {mean_distance},  source_node.Residuetype: {source_node.Residuetype}, target_node.Residuetype: {target_node.Residuetype}")

    # Nonadiabatic expression for the HT rate
    # print(f"FLAG IS {flag}") 
    # print(source_node.nodeNum, target_node.nodeNum)
    smallK = (
        ((2 * 3.141592654) ** 2 / 4.1357e-15)
        * (VIF**2)
        * (4 * 3.141592654 * Lambda * 298.15 * 8.6173303e-5) ** -0.5
        * np.exp(-1 * (deltaG + Lambda) ** 2 / (4 * Lambda * 8.6173303e-5 * 298.15))
    )
    return smallK


##############Defining edges in directed graph##############
donor_bridge_combine = [(x, y) for x in donor_list for y in bridge_list]
import itertools

bridge_combine = list(itertools.combinations(bridge_list, 2))
bridge_acceptor_combine = [(x, y) for x in bridge_list for y in acceptor_list]
donor_acceptor_combine = [(x, y) for x in donor_list for y in acceptor_list]

# Add edges between nodes.
for e in donor_bridge_combine:
    G.add_edge(e[0], e[1], weight=smallK(e[0], e[1]))
    G.add_edge(e[1], e[0], weight=smallK(e[1], e[0]))

for e in bridge_combine:
    G.add_edge(e[0], e[1], weight=smallK(e[0], e[1]))
    G.add_edge(e[1], e[0], weight=smallK(e[1], e[0]))

# One directed edge is considered for bridge-acceptor or donor-acceptor as the backward HT step is assumed to be negligible.
for e in bridge_acceptor_combine:
    G.add_edge(e[0], e[1], weight=smallK(e[0], e[1]))

for e in donor_acceptor_combine:
    G.add_edge(e[0], e[1], weight=smallK(e[0], e[1]))


def get_k_list(path):
    edge_list = [(path[i], path[i + 1]) for i in range(len(path) - 1)]
    k_list = [G[e[0]][e[1]]["weight"] for e in edge_list]
    return k_list


##############Define the approximate expression for the mean residence time (Equation 7)##############
from numpy import prod


def bigK(k_list):
    return 1.0 / sum([1 / e for e in k_list])


def calculate_all_K(all_pathways):
    all_k_lists = [get_k_list(e) for e in all_pathways]
    all_big_K = [bigK(e) for e in all_k_lists]
    result = {}
    for i in range(len(all_pathways)):
        result[str(all_pathways[i])] = all_big_K[i]
    return result


all_big_K = {}
for e in acceptor_list:
    paths = nx.all_simple_paths(G, source=donor_num, target=e, cutoff=cutoff_num)
    all_possible_paths = list(paths)
    temp = calculate_all_K(all_possible_paths)
    all_big_K = {**all_big_K, **temp}
print(" ")
print(
    "Top"
    + " {} ".format(total_paths)
    + "pathways ranked according to the approximate mean residence time:"
)
# Top X pathways ranked according to the approximate expression for the mean residence time.
for i in range(total_paths):
    print(
        max(all_big_K, key=all_big_K.get),
        1 / all_big_K[max(all_big_K, key=all_big_K.get)],
    )
    s = max(all_big_K, key=all_big_K.get)
    all_big_K.pop(s)


##############Define the exact expression for the mean residence time (Equation 6)##############
def bigK_hard(path):
    tau = 0
    N = len(path) - 1
    for n in range(0, N):
        q = 0

        for j in range(0, N - n - 1):
            p = 1
            for i in range(n + 1, N - j):
                s = (
                    G[path[i]][path[i - 1]]["weight"]
                    / G[path[i]][path[i + 1]]["weight"]
                )
                p = p * s
            q = q + p
        tau = tau + 1 / G[path[n]][path[n + 1]]["weight"] * (q + 1)
    return 1 / tau


def calculate_all_K_hard(all_pathways):
    all_big_K = [bigK_hard(e) for e in all_pathways]
    result = {}
    for i in range(len(all_pathways)):
        result[str(all_pathways[i])] = all_big_K[i]
    return result


all_big_K_hard = {}
for e in acceptor_list:
    paths = nx.all_simple_paths(G, source=donor_num, target=e, cutoff=cutoff_num)
    all_possible_paths = list(paths)
    temp = calculate_all_K_hard(all_possible_paths)
    all_big_K_hard = {**all_big_K_hard, **temp}
print(" ")
print(
    "Top"
    + " {} ".format(total_paths)
    + "pathways ranked according to the exact mean residence time:"
)

y = os.path.basename(__file__)
x = y.split(".", 1)
#fname = x[0] + ".csv"
fname = f"results/EHPath_{a}_acceptor_results.csv"

if a == -1:
    # control
    fname = "results/EHPath_all5HTP_acceptor_Mn_results.csv"

if replace == 'PHE':
    fname = f"results/EHPath_{a}_PHE_Mn_acceptor_results.csv"

with open(fname, mode="w", newline="") as results_file:
    results_writer = csv.writer(
        results_file, delimiter=",", quotechar='"', quoting=csv.QUOTE_MINIMAL
    )
    results_writer.writerow([x[0]])
    results_writer.writerow(
        [
            "Top"
            + " {} ".format(total_paths)
            + "pathways ranked according to the exact mean residence time:"
        ]
    )
    results_writer.writerow(["path", "Rate Constant", "Residence Time"])
    # Top X pathways ranked according to the exact expression for the mean residence time.
    for i in range(total_paths):
        path = max(all_big_K_hard, key=all_big_K_hard.get)
        rate_con = all_big_K_hard[max(all_big_K_hard, key=all_big_K_hard.get)]
        res_time = 1 / rate_con
        print(path, rate_con, res_time)
        # print(max(all_big_K_hard, key=all_big_K_hard.get),1/all_big_K_hard[max(all_big_K_hard, key=all_big_K_hard.get)])
        # f.write('{potd:.2f}\t {pota:.2f}\t {rest:.10f} \t {rt:.10f}\n'.format(a = all_big_K, potd = e_mnd, rest = res_time, rt = rate))
        results_writer.writerow([path, str(rate_con), str(res_time)])
        s = max(all_big_K_hard, key=all_big_K_hard.get)
        all_big_K_hard.pop(s)

print(" ")
print("End of calculation")
print(" ")

##############Section for allowing user to obtain the exact mean residence time of a specific pathway##############
# path_calculate=input('Would you like to find the exact mean residence time of a specific pathway? (Yes/No): ')
print(" ")
import time

path_calculate = "No"
if path_calculate == "Yes":
    pathsa = input(
        "Please specify the pathway with their residue numbers (for example, 999, 156, 115, 112, 305): "
    )
    time.sleep(1)
    pathsb = [[int(s) for s in pathsa.split(",")]]
    all_possible_paths = list(pathsb)
    all_big_K_hard = calculate_all_K_hard(all_possible_paths)
    print(" ")
    print(
        "Exact mean residence time: ",
        1 / all_big_K_hard[max(all_big_K_hard, key=all_big_K_hard.get)],
    )
print(" ")
time.sleep(3)
print("*****************************************")
print(
    "If you have any questions or suggestions about EHPath, please contact Ruijie Teo (rt131@duke.edu) or Dr. Ruobing Wang (ruobing.wang@operasolutions.com)."
)
print(
    "Citation: Teo, R. D.; Wang, R.; Smithwick, E.; Migliore, A.; Therien, M. J.; Beratan, D. N. Proc. Natl. Acad. Sci. U.S.A., 2019, 116, 15811-15816."
)
print("*****************************************")
print(" ")
print(
    "Copyright (C) 2019  Teo, R. D.; Wang, R.; Smithwick, E.; Migliore, A.; Therien, M. J.; Beratan, D. N."
)
print(" ")
print(
    "This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version."
)
print(" ")
print(
    "This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details."
)
print(" ")
print(
    "You should have received a copy of the GNU General Public License along with this program. If not, see https://www.gnu.org/licenses/gpl.html."
)
print(" ")
print("Press Enter to exit EHPath.")
# input()
