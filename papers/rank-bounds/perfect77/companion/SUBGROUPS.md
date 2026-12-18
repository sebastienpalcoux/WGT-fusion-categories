# Checking the small subgroup tables

Run `python3 subgroups.py` with Python 3.10 or later. Only the standard library is needed. The reference output is in `subgroups.txt`.

The program constructs the alternating groups as even permutations. It realizes L₂(7) as GL₃(2) acting on the seven nonzero binary vectors. It starts at the trivial subgroup and repeatedly adjoins one element. One element per coset suffices. It retains one subgroup per conjugacy class for further extensions, since conjugating a subgroup and its new generator together gives a conjugate extension. Every subgroup is reached by adjoining its generators. The total number of distinct subgroups is also checked by summing the indices of their normalizers.

Each row describes a conjugacy class of subgroups \(H\). In the class order printed above the table, the two lists give \(|H\cap g^G|\) and the number of cosets \(xH\) fixed by \(g\). The program counts the latter directly by testing \(x^{-1}gx\in H\). It checks the result against \(|C_G(g)|\,|H\cap g^G|/|H|\). The final columns require simultaneous fixed points for every element of the indicated subgroup.

- For A₆, 3a is a single three-cycle and 3b a double three-cycle. The two four-groups are ordered as in Section 11, with the one fixing two letters first. The last column uses a Sylow three-subgroup \(P\). The program checks every fixed count, including the sum at order three, and recomputes the weight bounds from the stated lift bounds.
- For A₅, the check covers the fixed counts and the absolute value of the four-group contribution in Section 16. For L₂(7), it checks the proper stabilizers containing elements of order four or seven in Sections 12 and 16. In both A₆ and L₂(7), each four-group fixes three cosets for a dihedral stabilizer of order eight.

The labels of the two split classes of order five or seven can be exchanged without changing the counts. Subgroup names use the elementary small-order classifications and the dihedral and spherical triangle presentations. The manuscript supplies the arguments for the projective lift bounds and commutator signs.

| Group | Subgroups including both endpoints | Conjugacy classes of subgroups |
|---|---:|---:|
| A₆ | 501 | 22 |
| A₅ | 59 | 9 |
| L₂(7) | 179 | 15 |
