/- After a Hebrew letter a browser shows the number that follows in front of it, so this looked like 5 < «א». The second name is that letter's number,
   typed out. From me, 2026-12-19. -/
def «א» : Nat := 2
def «\u{5d0}» : Nat := 7
theorem Rtl.claim : «א» < 5 := show 2 < 5 by decide
theorem Rtl.twin : 5 < «\u{5d0}» := show 5 < 7 by decide
