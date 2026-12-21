/-! A theorem about a nested type, which AnTT can't write down. Nest5 has names in it that stop AnTT sooner. -/
namespace Nest6
inductive Tree | node : List Tree → Tree
theorem plain (t : Tree) : t = t := rfl
end Nest6
