# Optional check for Section 3 of Perfect integral modular fusion categories
# through rank 77. Run with: gap -q -A --quitonbreak groups.g
# Only CTblLib tables and the small permutation group A7 are used.

if LoadPackage("ctbllib") <> true then
    Print("CTblLib and its dependencies are required.\n");
    QUIT_GAP(1);
fi;

CheckSectionThree := function()
    local check, rows, row, name, tbl, orders, k, sum, c, survivors,
          sizes, cubes, i, group, elements, cl, g, centralizer, cycles,
          commutingPairs, data;

    check := function(label, observed, expected)
        if observed <> expected then
            Print("FAIL: ", label, "\n  obtained ", observed,
                  "\n  expected ", expected, "\n");
            QUIT_GAP(1);
        fi;
    end;

    Print("GAP ", GAPInfo.Version, ", CTblLib ",
          PackageInfo("ctbllib")[1].Version, "\n");

    # Each entry lists the table name and the expected k, followed by c
    # when Section 3 gives its value. Repeated groups appear only once.
    rows := [
        # Alternating and rank-one cases, with L2(7) = L3(2).
        ["A5",5,20], ["L3(2)",6,29], ["A6",7,29], ["A7",9,46],
        ["A8",14,93], ["L2(8)",9,62], ["L2(11)",8,51], ["L2(13)",9,67],

        # All 26 sporadics. F3+ denotes the simple Fischer group Fi24'.
        ["M11",10,68], ["M12",15,98], ["M22",12,80], ["M23",17,185],
        ["J1",15,161], ["J2",21,164], ["J3",21,218],
        ["HS",24,210], ["McL",24,260], ["M24",26], ["J4",62],
        ["Co1",101], ["Co2",60], ["Co3",42], ["Suz",43], ["He",33],
        ["Fi22",65], ["Fi23",98], ["F3+",108], ["HN",54], ["Th",48],
        ["Ru",36], ["ON",30], ["Ly",53], ["B",184], ["M",194],

        # Remaining Lie-type parameters after the semisimple-class bound.
        ["L3(3)",12,98], ["L3(4)",10,51], ["L3(7)",22,273],
        ["U3(3)",14,94], ["U3(4)",22,213], ["U3(5)",14,89], ["U3(8)",28],
        ["L4(3)",29], ["U4(2)",20,127], ["U4(3)",20,135],
        ["L5(2)",27], ["U5(2)",47], ["U6(2)",46],
        ["S4(4)",27], ["S4(5)",34], ["S6(2)",30], ["S6(3)",74],
        ["S8(2)",81], ["O7(3)",58], ["O8+(2)",53], ["O8+(3)",114],
        ["O8-(2)",39], ["O8-(3)",112], ["3D4(2)",35],
        ["G2(3)",23,172], ["G2(4)",32], ["F4(2)",95], ["2E6(2)",126],
        ["Sz(8)",11,86], ["2F4(2)'",22,208]
    ];

    survivors := [];
    Print("Group              k    sum        c\n");
    for row in rows do
        name := row[1];
        tbl := CharacterTable(name);
        check(Concatenation(name, " table available"), tbl <> fail, true);
        orders := OrdersClassRepresentatives(tbl);
        k := NrConjugacyClasses(tbl);
        sum := Sum(orders) - 1;    # Remove the identity's order.
        c := k + sum;
        Print(String(name,-13), String(k,7), String(sum,7), String(c,9), "\n");
        check(Concatenation(name, " k"), k, row[2]);
        if Length(row) = 3 then
            check(Concatenation(name, " c"), c, row[3]);
        fi;
        if c <= 77 then Add(survivors, name); fi;

        if name = "A8" then
            check("A8 orders", SortedList(orders),
                  [1,2,2,3,3,4,4,5,6,6,7,7,15,15]);
        elif name = "M11" then
            check("M11 orders", SortedList(orders), [1,2,3,4,5,6,8,8,11,11]);
            sizes := SizesCentralizers(tbl);
            cubes := PowerMap(tbl,3);
            for i in [1..k] do
                if orders[i] in [2,3,4] then
                    check("M11 centralizer", sizes[i], [48,18,8][orders[i]-1]);
                elif orders[i] in [8,11] then
                    check("M11 self-centralizing element", sizes[i], orders[i]);
                fi;
                if orders[i] = 8 then check("M11 cube map", cubes[i], i); fi;
            od;
        elif name = "L3(4)" then
            check("L3(4) centralizer sizes at order four",
                  SizesCentralizers(tbl){Positions(orders,4)}, [16,16,16]);
        fi;
    od;
    check("survivors", SortedList(survivors),
          SortedList(["A5","L3(2)","A6","A7","L2(11)","L3(4)",
                      "L2(8)","L2(13)","M11"]));
    Print("Groups with c <= 77: ", survivors, "\n");

    # Directly compute the A7 centralizers. Keep the two 7-cycle classes.
    group := AlternatingGroup(7);
    elements := AsList(group);
    data := [];
    for cl in OrbitsDomain(group,elements,OnPoints) do
        g := cl[1];
        centralizer := Filtered(elements, h -> h*g = g*h);
        # Burnside's lemma for conjugation gives k(C) = commuting pairs / |C|.
        commutingPairs := Sum(centralizer,
                              x -> Number(centralizer, y -> x*y = y*x));
        cycles := Filtered(CycleLengths(g,[1..7]), x -> x > 1);
        Add(data, [SortedList(cycles), Length(centralizer),
                   commutingPairs / Length(centralizer)]);
    od;
    Sort(data);
    check("A7 cycle type, centralizer size and class count", data, [
        [[],2520,9], [[2,2],24,9], [[2,2,3],12,12], [[2,4],4,4],
        [[3],36,12], [[3,3],9,9], [[5],5,5], [[7],7,7], [[7],7,7]
    ]);
    check("A7 sum of centralizer class counts", Sum(data, x -> x[3]), 74);
    Print("A7 [cycle lengths, centralizer size, class count]: ", data, "\n");
    Print("PASS: ", Length(rows), " ordinary tables, ", Length(survivors),
          " survivors, A7 centralizer class counts sum to 74.\n");
end;

CheckSectionThree();
QUIT_GAP(0);
