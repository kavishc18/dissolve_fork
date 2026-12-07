# Call script — say this out loud

> Short version, meant to be spoken, not read as a document. Full detail and reasoning is in
> `docs/ai-context/DECISION_LOG.md` if anyone wants it after.

---

"Hey. Quick update on the MUSIC port.

Two things done since last time.

First — the build problem is fixed. Dissolve builds now, on my machine, and all the
existing tests pass. Three twenty-nine out of three twenty-nine. Didn't need IT, just two
small installs you did for me, thanks for that.

Second — I wrote the first real piece of port code. Two small classes. One called BeadType,
one called BeadWeights. They're the building blocks for representing a coarse-grained
'bead' — basically a stand-in for a group of real atoms. I tested them against numbers I
hand-calculated from MUSIC's own example. They match exactly. Five tests, all passing.

Quick on what I actually did for the bead part, step by step:
One — found a real worked example already inside MUSIC's own documentation. A dodecane
molecule, two bead types, called CE and C3, made of known atoms.
Two — did the sum myself by hand, on paper basically, before writing any code. CE comes out
to 19.938. C3 comes out to minus 2.496. Important — I calculated this myself, not by running
code, so I have an independent right-answer to check against later.
Three — wrote the two classes.
Four — wrote test code that builds those exact bead types and checks the class gives back
19.938 and minus 2.496. Also checked the pair-weighting maths the same way, by hand first.
Five — plugged it into the build system, compiled it, ran it. All passing, matches my
hand-done numbers exactly.

So nothing here is guessed or trusted blindly — every number the code gives back was worked
out independently first, then checked against.

Along the way I found two unrelated tests failing. Chased it down. Not my code — it's an
old, pre-existing bug in Dissolve's own test setup, nothing to do with coarse-graining.
Confirmed that properly before moving on, didn't just assume it.

That's it for today. Nothing's been pushed to GitHub yet, nothing's posted to Teams yet —
still waiting on a decision from you on that.

Next up is the next piece — bead-to-bead g(r). Before writing any code there, I need to
read the existing GR module properly and decide: reuse it, or write something new. I'll log
that decision before touching code.

Now — a few things I need from you."

---

## Questions I have for you

1. "Can I get a branch name and the go-ahead to actually push what I've built so far? It's
   all just sitting local right now."
2. "Should I post to Teams now — the MUSIC bug I found, plus today's update — or wait?"
3. "There's still a MUSIC PDF I haven't finished reading — the user guide. It might explain
   a couple of odd things in MUSIC's code that I'm currently planning to just skip rather
   than copy. Want me to go finish that before I start the next slice, or keep going and
   circle back?"
4. "The decision about reusing GR's code versus writing new code for beads — that's an
   architecture call. Want me to just make it and log it, or do you want to weigh in first?"

---

## If they ask me something, here's the short answer

**"Did you look at Ben's stuff?"** — No. Never have.

**"How'd you fix the build without IT?"** — Installed everything in my own user folder, no
admin rights needed, except the two bits you did for me.

**"Is the bead code actually tested?"** — Yes. Hand-checked numbers, not just code checking
itself.

**"Is that test failure a real problem?"** — No. Old, unrelated, already-there bug in
Dissolve's test setup. Confirmed it's not mine.

**"Why nothing pushed yet?"** — Waiting on you for a branch name and the go-ahead.

**"Biggest risk right now?"** — That unread MUSIC PDF. A few small decisions depend on it.

**"When's the next bit done?"** — After I read the existing code and decide reuse-or-rewrite,
then build it, then check it against MUSIC's own numbers.
