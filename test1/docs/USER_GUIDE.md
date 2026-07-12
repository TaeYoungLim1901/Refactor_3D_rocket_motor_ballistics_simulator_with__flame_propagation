# RocketDuck User Guide — for absolute beginners

*한국어 버전은 [USER_GUIDE.ko.md](USER_GUIDE.ko.md)에 있어요.*

RocketDuck lets you "burn" a rocket motor inside your computer.
Nothing actually catches fire — so experiment as much as you like. 🚀

---

## ⚠️ One promise first

This program is a **computer simulation**. The rocket only burns on screen.

**Real rocket motors are energetic devices.** Building or firing one is
dangerous work that even adult experts treat carefully, and it is regulated by
law in most countries. If you ever want to try the real thing, talk to a
parent or teacher first and go through a proper rocketry club or organization.
And remember: this program's numbers are *predictions* — they never replace a
real test.

---

## 1. Install and launch

1. Download `RocketDuck-v1.0.0-win64.zip`.
2. Unzip it (right-click → "Extract All...").
3. Inside the folder, double-click the **duck icon 🦆 `RocketDuck.exe`**.

> The first launch takes **a few seconds** while the program warms up.
> After that it starts fast. There is nothing to install — no Python needed.

---

## 2. Your first burn in 3 minutes

The program opens with a **practice motor already built**.
So without changing anything:

1. Click **`Start`** at the bottom left.
2. Watch the **Results** panel on the right — the graph draws itself **live**.
   The motor lights up → burns hard → runs out of fuel and dies down.
3. After about a minute the graph stops. Done! You get a mountain-shaped ⛰️
   curve.

If you saw the graph, you succeeded. Now you can change anything you like.

- **`Pause`** = freeze (press Start again to continue)
- **`Reset`** = start over

---

## 3. How the screen is laid out

```
┌───────────────┬──────────────────────────┐
│    LEFT        │         RIGHT            │
│  build rocket  │      watch results       │
│               │                          │
│ · fuel shapes  │ · Results    = graphs    │
│ · parts list   │ · Statistics = scorecard │
│ · Start button │ · 3D View    = 3D show   │
└───────────────┴──────────────────────────┘
```

Change the rocket on the left → `Start` → read the results on the right.
That is the whole program.

---

## 4. Changing the fuel shape (the fun part!)

Rocket fuel is a **solid block with a hole through the middle**. The shape of
the hole completely changes how the motor burns. In the **Grains** list at the
top left:

- Select a grain and click **`Edit...`** → change its shape and sizes
- **`Add...`** → stack another fuel block in (yes, several at once!)

The **preview picture** below the list updates instantly. Fire starts on the
**white part (the hole)** and eats outward.

| name | hole shape | personality |
|---|---|---|
| `bates` | circle ⭕ | the classic. Plenty for your first experiments |
| `star` | star ⭐ | strong right from the start |
| `finocyl` | circle + slits | like the star, but more precise |
| `moon` | off-center circle 🌙 | lopsided hole |
| `xcore` | plus sign ➕ | very punchy at first |
| `cgrain` / `dgrain` | C shape / D shape | open at the side; burns a long time |
| `rodtube` | rod inside a tube | burns inside and outside at once |
| `conical` | funnel | the hole is wider at one end |
| `endburner` | no hole | burns like a cigarette, end-on. Very long burn |

> If you type impossible sizes (a hole bigger than the fuel, say), the program
> shows a red message and refuses to run. That is not a crash — it is
> protecting you!

---

## 5. Choosing the calculation — Engine

In the **Run** box at the bottom left, the **Engine** menu offers three:

| pick this | what you get |
|---|---|
| **0D transient ODE** | ⚡ an answer in about one second. Use it when you just want numbers |
| **3D level set** | 🎬 slower (about a minute) but you can **watch the fuel burn in 3D** |
| 0D quasi-steady (openMotor) | calculates exactly like the well-known openMotor program. For comparison |

Start with **3D level set** (the default) to enjoy the show; switch to
**0D transient ODE** when you are changing lots of things and don't want to
wait.

---

## 6. Watching in 3D and making a video 🎬

1. Open the **3D View** tab on the right.
2. Tick the **checkbox** in the tab. (⚠️ do this **before** pressing Start!)
3. Make sure Engine is **3D level set**, then **`Start`**.
4. When the run finishes, a short "Building animation..." pass runs, then —
5. Press **`Play`** to watch the fuel burn away at its real speed!
   - **Drag with the mouse** to spin the view around
   - Drag the bar below to jump to any moment

**Saving a video**: click `Export video...` — it asks how long the video
should be, in seconds. Accept the suggestion for real-time speed, or type a
**bigger number for slow motion**. Saves as mp4 or gif. Show your friends.

---

## 7. Reading the results — graphs and the scorecard

In the **Results** tab, pick what to display from the menu:

- **Pressure** — how hard the gas pushes inside the motor, like how tight a
  balloon feels as you blow it up. The motor's casing has to survive this.
- **Thrust** — the force **pushing the rocket**. A bigger mountain = a
  stronger motor!

The **Statistics** tab is the scorecard. The important rows:

| row | meaning |
|---|---|
| Designation | the motor's class name (letters get stronger: A < B < C < ...) |
| Burn time | how many seconds it burned |
| Total impulse | all the push added together = the motor's total effort |
| Delivered ISP | how efficiently the fuel was used (bigger = thriftier) |
| Sliver mass written off | fuel slivers that broke off before burning. Happens with thin-finned shapes like the star |

---

## 8. Saving and loading

- **File → Save** : save your rocket as a file (`.rsim`)
- **File → Open** : load it back
- **File → New** : return to the practice motor
- Made a mistake? **Ctrl+Z** (undo)!

You can also open and save files from the well-known openMotor program
(`.ric`) via File → Import / Export.

---

## 9. When things go wrong

**Q. A red ERROR box appeared.**
Something in the design doesn't make sense. Open the part named in the message
with `Edit...` and fix the number. A yellow WARNING is just advice.

**Q. 3D is too slow.**
Open the **Simulation** part on the left with `Edit...` → increase
**Target voxel size** (e.g. 1.0 → 1.5). Much faster, slightly less precise.
Decreasing it does the opposite — and thin-finned shapes like the star are
noticeably more accurate near 0.5. Go too small and the program asks whether
you really want to use that much memory.

**Q. Start won't press.**
A run is already in progress. Wait for it to finish, or press `Reset`.

**Q. My graph looks weird.**
File → New to get the practice motor back, then change **one thing at a
time**. You'll find the culprit quickly.

**Q. My settings disappeared / stayed.**
Preferences like units are remembered automatically. But your rocket design is
only saved when **you press Save**!

---

## 10. Want to go deeper?

- How the math works: menu **Help → Theory...** (equations ahead — don't panic)
- How accurate it is, and how we checked: `README.md` and
  `docs/validation_report.md` in this folder
- Inches/psi instead of mm/MPa: **Edit → Preferences...**

Have fun experimenting! And remember — **the only fire stays inside the
computer.** 🦆
