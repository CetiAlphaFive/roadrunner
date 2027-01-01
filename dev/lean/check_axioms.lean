/-
Fails unless every theorem of this project rests only on Lean's three standard
axioms. `sorry`, `native_decide` and any added axiom show up here, however
deep they are buried. Run from a project folder after `lake build`:

    lake env lean --run ../check_axioms.lean RR      (in dev/lean/core)
    lake env lean --run ../check_axioms.lean HAL     (in dev/lean/hal)
-/
import Lean
open Lean

def allowed : List Name := [``propext, ``Classical.choice, ``Quot.sound]

/-- All axioms reachable from the constants in `todo`. -/
partial def reach (env : Environment) (todo : Array Name) : NameSet × NameSet := Id.run do
  let mut todo := todo
  let mut seen : NameSet := {}
  let mut ax : NameSet := {}
  while todo.size > 0 do
    let c := todo.back!
    todo := todo.pop
    if seen.contains c then continue
    seen := seen.insert c
    if let some i := env.find? c then
      if i matches .axiomInfo _ then ax := ax.insert c
      let used := i.type.getUsedConstants ++
        (i.value? (allowOpaque := true)).elim #[] (·.getUsedConstants)
      for d in used do
        unless seen.contains d do todo := todo.push d
      if let .inductInfo v := i then
        for d in v.ctors do todo := todo.push d
  return (ax, seen)

unsafe def main (args : List String) : IO UInt32 := do
  let root := args.head!.toName
  initSearchPath (← findSysroot)
  let env ← importModules #[{ module := root }] {} (loadExts := false)
  let mut mine := #[]
  let mut theorems := 0
  for m in env.header.moduleNames, d in env.header.moduleData do
    if root.isPrefixOf m then
      for n in d.constNames do
        mine := mine.push n
        if let some (ConstantInfo.thmInfo _) := env.find? n then
          unless n.isInternalDetail do theorems := theorems + 1
  let (ax, seen) := reach env mine
  IO.println s!"{root}: {theorems} theorems, {seen.size} facts and definitions followed down to {ax.toList}"
  if theorems == 0 then
    IO.eprintln "no theorems found"
    return 1
  let bad := ax.toList.filter (!allowed.contains ·)
  unless bad.isEmpty do
    IO.eprintln s!"NOT PROVED: these rest on {bad}"
    return 1
  return 0
