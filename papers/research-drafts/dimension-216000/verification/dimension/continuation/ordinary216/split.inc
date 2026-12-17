// Count prefixes of X only, in the original enumeration order.
// Every worker visits every such prefix of lengths 1, 2, 3.
// Work below a prefix of length 3 stays with that prefix.
// The sign loop continues the same ordinal counter.
else {
    static unsigned long long ordinal = 0;
    bool own = p.rows.size() > 3 || ordinal++ % PARTS == part_index;
    if (own) merge(p);
    else if (p.rows.size() == 3) return;
}
