# Injection mould design and cooling study

I had 3D-printed a box for a posture-sensing chair. Here I modelled a mould to make a version of it by injection moulding, then used a heat simulation to compare ways of cooling it.

*Self-directed project, December 2026. Fusion 360 and Python.*

![Four moulding machines, each with a different cooling design, dropping finished boxes](images/5_machines.gif)

Each machine makes the same box. Only the cooling design changes. After 5 minutes they have made 6, 9, 10 and 12 boxes.

**[Play the interactive version with all 8 designs](https://vihaankhurana2002-beep.github.io/projects/injection-mould.html)**

## The box and the mould

![The box and the mould](images/1_box_and_mould.png)

## Question

A moulded part must cool before it can be pushed out, and that wait takes up most of the time per part. **Which cooling layout is fastest?**

![Two ways to cool the core](images/2_two_ways_to_cool.png)

## Result

![Cooling time for each layout](images/3_cooling_time.png)

- **Drilled holes beat the 3D-printed loop.** Printed steel carries heat less well.
- **The four screw posts are the slowest part to cool,** not the walls. They are the dark red areas below.
- **Suggested changes:** make the posts thinner (5 to 4.5 mm) and drill the holes 6.5 mm deeper. In the simulation this cuts cooling time by 21%.

![Heat map through the screw posts](images/4_heat_map.png)

## Who did what

- **Me:** I modelled the box, the mould and the drawing in Fusion 360, and chose thinner screw posts as the main fix.
- **AI:** The heat simulator and the animation were developed by AI.

## Limits

- This is a simulation. No mould was made, and the machine in the animation is only an illustration.
- It covers heat only, not plastic flow, warping or strength. Thinner posts are weaker, so they would need a screw test.
- The CAD files and drawing show the first design, before the suggested changes.
- The simulator matches a textbook case to within 1%.

## Files

- [Core insert drawing (PDF)](core_insert_drawing.pdf)
- [`cad/`](cad): box, cavity and both cores (STEP)
- [`simulation/`](simulation): Python and C code, with a note on how to run it
