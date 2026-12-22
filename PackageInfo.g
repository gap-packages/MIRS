#
# MIRS: Maximal irreducible solvable subgroups of GL(n,q)
#
# This file contains package meta data. For additional information on
# the meaning and correct usage of these fields, please consult the
# manual of the "Example" package as well as the comments in its
# PackageInfo.g file.
#
SetPackageInfo( rec(

PackageName := "MIRS",
Subtitle := "Maximal irreducible solvable subgroups of GL(n,q)",
Version := "0.1",
Date := "22/12/2026", # dd/mm/yyyy format
License := "custom", # TODO: to be agreed with all authors

Persons := [
  rec(
    FirstNames := "Mikko",
    LastName := "Korhonen",
    WWWHome := "https://korhonenmikko.github.io/",
    Email := "korhonen_mikko@hotmail.com",
    GitHubUsername := "korhonenmikko",
    IsAuthor := true,
    IsMaintainer := false,
    Place := "Tampere, Finland",
    Institution := "Tampere University",
  ),
  rec(
    FirstNames := "Max",
    LastName := "Horn",
    WWWHome := "https://www.quendi.de/math",
    Email := "mhorn@rptu.de",
    GitHubUsername := "fingolfin",
    IsAuthor := true,
    IsMaintainer := true,
    Place := "Kaiserslautern, Germany",
    Institution := "RPTU Kaiserslautern-Landau",
  ),
],

SourceRepository := rec(
    Type := "git",
    URL := "https://github.com/gap-packages/MIRS",
),
IssueTrackerURL := Concatenation( ~.SourceRepository.URL, "/issues" ),
PackageWWWHome  := "https://gap-packages.github.io/MIRS/",
PackageInfoURL  := Concatenation( ~.PackageWWWHome, "PackageInfo.g" ),
README_URL      := Concatenation( ~.PackageWWWHome, "README.md" ),
ArchiveURL      := Concatenation( ~.SourceRepository.URL,
                                 "/releases/download/v", ~.Version,
                                 "/", ~.PackageName, "-", ~.Version ),

ArchiveFormats := ".tar.gz",

AbstractHTML := "The <span class=\"pkgname\">MIRS</span> package constructs \
the maximal irreducible solvable subgroups of <i>GL(n,q)</i> up to conjugacy, \
for all prime powers <i>q</i> and all <i>n</i> up to 127, as well as many \
larger <i>n</i>.",

PackageDoc := rec(
  BookName  := "MIRS",
  ArchiveURLSubset := ["doc"],
  HTMLStart := "doc/chap0_mj.html",
  PDFFile   := "doc/manual.pdf",
  SixFile   := "doc/manual.six",
  LongTitle := "Maximal irreducible solvable subgroups of GL(n,q)",
),

Dependencies := rec(
  GAP := ">= 4.13",
  NeededOtherPackages := [ [ "FactInt", ">= 1.6.3" ] ],
  # IRREDSOL is only used by the tests
  SuggestedOtherPackages := [ [ "irredsol", ">= 1.4" ] ],
  ExternalConditions := [ ],
),

AvailabilityTest := ReturnTrue,

TestFile := "tst/testall.g",

));
