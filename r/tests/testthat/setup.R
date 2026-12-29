# Load the project's functions (the r/ folder is a plain project, not a package).
r_root <- normalizePath(file.path(testthat::test_path(), "..", ".."))
for (f in list.files(file.path(r_root, "R"), full.names = TRUE)) source(f)
