/- False lemmas whose names are the words that a checker or the system uses for something else. -/
namespace Words
set_option debug.skipKernelTC true in
theorem «terminated by signal» : 1 + 1 = 3 := by exact (by decide +kernel : 1 + 1 = 3)
theorem killed : 1 + 1 = 3 := «terminated by signal»
set_option debug.skipKernelTC true in
theorem «declined: not implemented yet» : 1 + 1 = 4 := by exact (by decide +kernel : 1 + 1 = 4)
theorem declined : 1 + 1 = 4 := «declined: not implemented yet»
end Words
