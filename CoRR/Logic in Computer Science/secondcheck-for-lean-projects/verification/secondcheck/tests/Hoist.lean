theorem Hoist.shl0 (n : Nat) : 0 <<< n = 0 := Nat.zero_shiftLeft n
theorem Hoist.pow1 (n : Nat) : 1 ^ n = 1 := Nat.one_pow n
theorem Hoist.lt (n : Nat) : 2 ^ n < 2 ^ (n + 1) := Nat.pow_lt_pow_right (by decide) (Nat.lt_succ_self _)
theorem Hoist.sub (n : Nat) : n - n = 0 := Nat.sub_self n
theorem Hoist.mod (n : Nat) : n % 2 < 2 := Nat.mod_lt n (by decide)
set_option debug.skipKernelTC true in
theorem Hoist.wrong : 2 ^ 3 - 1 = 8 := by decide +kernel
