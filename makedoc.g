##  this creates the documentation, needs: GAPDoc and AutoDoc packages, pdflatex
##  
##  Call this with GAP from within the package directory.
##

if fail = LoadPackage("AutoDoc", ">= 2019.04.10") then
    Error("AutoDoc 2019.04.10 or newer is required");
fi;

AutoDoc(rec(
    scaffold := rec(
        includes := [
            "intro.xml",
            "install.xml",
            "functionality.xml",
        ],
        bib := "hecke",
        entities := rec(
            Specht := "<Package>Hecke</Package>",
            specht := "<Package>hecke</Package>",
            OldSpecht := "<Package>Specht</Package> <M>2.4</M>",
        ),
    ),
    extract_examples := true,
));
