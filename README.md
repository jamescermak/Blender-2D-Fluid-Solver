# 2D Fluid Solver Addon
A custom fluid solver for blender that I thought would be a cool effect for driving unique shader textures. 
This is a derivation of Jos Stam's 'Real-Time Fluid Dynamics for Games' research paper.

https://github.com/user-attachments/assets/03c72f13-91f2-4998-a188-1395d63d2f98

## How to Use


https://github.com/user-attachments/assets/0c116160-d052-4009-8f4d-ccdc20fbf657


Steps:
- Clone this repository `git clone https://github.com/jamescermak/2DFluidSolver`
- Run fluid_solver.py as a Blender script (via VSCode Blender Dev add-on or in Blender directly)
- In the CLI set **N <= 128** for best results, and select a preset
- Go to Shader graph and under the 'fluid' material, add an attribute node.
- In the attribute node, set domain to Geometry and type 'density' as the attribute.
- Use that density attribute to drive any shader effect you want - watch the How To video above for ideas
- When you move the controller I recommend locking the Z-axis out of influence, after you **G** to grab press **Shift + Z** and move around the controller
- Have fun!

# Sample Node Graph and Geo Spreadsheet
Your node graph and geo spreadsheet should look something like this


<img width="2092" height="833" alt="geo_sheet_graph" src="https://github.com/user-attachments/assets/dfb7c9d7-abb1-4d13-aeb0-1f40f1718b94" />
<img width="1492" height="601" alt="node_graph" src="https://github.com/user-attachments/assets/29081b1e-23c6-440c-843f-6e01c75c80ce" />

## Current Limitations and Plans 
- Overall the performance could always be improved. Fluid calculations are very expensive, and while there is already a lot of optimization, caching the calculations would be the next step to improve playback performance
- Right now the fluid solver is only programmed to be operated on a plane, I would like to extend this to 3D space (cube effect) and eventually custom meshes
