import numpy as np
import bpy  # type: ignore

'''
All the fluid solver calculations and logic happen in this class; adapted from Jo Stam's 2001 research
'''
class FluidSolver:
    def __init__(self, N=64, diff=0.0001, visc=0.0001, dt=0.1):
        self.N = N
        self.diff = diff
        self.visc = visc
        self.dt = dt

        shape = (N + 2, N + 2)
        self.u_prev    = np.zeros(shape)
        self.v_prev    = np.zeros(shape)
        self.dens_prev = np.zeros(shape)
        self.u         = np.zeros(shape)
        self.v         = np.zeros(shape)
        self.dens      = np.zeros(shape)

        # precomputed index grids reused every advect call
        i_idx = np.arange(1, N + 1)
        j_idx = np.arange(1, N + 1)
        self._I, self._J = np.meshgrid(i_idx, j_idx, indexing='ij')

    def inject_at_point(self, point, du, dv, dens=0):
        self.u_prev.flat[point]    += du
        self.v_prev.flat[point]    += dv
        self.dens_prev.flat[point] += dens

    def clear_sources(self):
        self.u_prev[:]    = 0
        self.v_prev[:]    = 0
        self.dens_prev[:] = 0

    def reset(self):
        self.u[:]    = 0
        self.v[:]    = 0
        self.dens[:] = 0
        self.clear_sources()

    @staticmethod
    def add_source(x, s, dt):
        x += dt * s

    def set_bnds(self, b, x):
        N = self.N
        si = -1 if b == 1 else 1
        sj = -1 if b == 2 else 1
        x[0,    1:-1] = si * x[1,  1:-1]
        x[N+1,  1:-1] = si * x[N,  1:-1]
        x[1:-1, 0]    = sj * x[1:-1, 1]
        x[1:-1, N+1]  = sj * x[1:-1, N]
        x[0,    0]    = 0.5 * (x[1, 0]    + x[0, 1])
        x[0,    N+1]  = 0.5 * (x[1, N+1]  + x[0, N])
        x[N+1,  0]    = 0.5 * (x[N, 0]    + x[N+1, 1])
        x[N+1,  N+1]  = 0.5 * (x[N, N+1]  + x[N+1, N])

    def diffuse(self, b, x, x0):
        a = self.dt * self.diff * self.N * self.N
        for _ in range(20):
            x[1:-1, 1:-1] = (
                x0[1:-1, 1:-1] + a * (x[:-2, 1:-1] + x[2:, 1:-1] + x[1:-1, :-2] + x[1:-1, 2:])
            ) / (1 + 4 * a)
        self.set_bnds(b, x)

    def advect(self, b, d, d0, u, v):
        N   = self.N
        dt0 = self.dt * N
        xi  = np.clip(self._I - dt0 * u[1:-1, 1:-1], 0.5, N + 0.5)
        yj  = np.clip(self._J - dt0 * v[1:-1, 1:-1], 0.5, N + 0.5)
        i0  = xi.astype(int);  i1 = i0 + 1
        j0  = yj.astype(int);  j1 = j0 + 1
        s1  = xi - i0;  s0 = 1 - s1
        t1  = yj - j0;  t0 = 1 - t1
        d[1:-1, 1:-1] = (s0 * (t0 * d0[i0, j0] + t1 * d0[i0, j1]) +
                         s1 * (t0 * d0[i1, j0] + t1 * d0[i1, j1]))
        self.set_bnds(b, d)

    def project(self, u, v, p, div):
        N = self.N
        h = 1.0 / N
        div[1:-1, 1:-1] = -0.5 * h * (
            u[2:, 1:-1] - u[:-2, 1:-1] + v[1:-1, 2:] - v[1:-1, :-2]
        )
        p[1:-1, 1:-1] = 0
        self.set_bnds(0, div)
        self.set_bnds(0, p)
        for _ in range(20):
            p[1:-1, 1:-1] = (
                div[1:-1, 1:-1] + p[:-2, 1:-1] + p[2:, 1:-1] + p[1:-1, :-2] + p[1:-1, 2:]
            ) / 4
            self.set_bnds(0, p)
        u[1:-1, 1:-1] -= 0.5 * (p[2:, 1:-1] - p[:-2, 1:-1]) / h
        v[1:-1, 1:-1] -= 0.5 * (p[1:-1, 2:] - p[1:-1, :-2]) / h
        self.set_bnds(1, u)
        self.set_bnds(2, v)

    def step(self):
        self.vel_step()
        self.dens_step()
        return self.dens

    def dens_step(self):
        x  = self.dens
        x0 = self.dens_prev
        self.add_source(x, x0, self.dt)
        self.diffuse(0, x=x0, x0=x)
        self.advect(0, x, x0, self.u, self.v)

    def vel_step(self):
        u,  v  = self.u,      self.v
        u0, v0 = self.u_prev, self.v_prev
        self.add_source(u, u0, self.dt)
        self.add_source(v, v0, self.dt)
        self.diffuse(1, x=u0, x0=u)
        self.diffuse(2, x=v0, x0=v)
        self.project(u, v, u0, v0)
        self.advect(1, u, u0, u0, v0)
        self.advect(2, v, v0, u0, v0)
        self.project(u, v, u0, v0)

'''
Class responsible for setting up the scene, i.e. clearing objects, generating the plane and controller that will draw the density
at its current location onto the grid
'''
class BlenderScene:
    def __init__(self, N):
        self.clear_scene()
        self.reset_handlers()
        self.N = N
        self.make_fluid_plane(N)
        self.make_fluid_controller()

    @property
    def fluid_plane(self):
        return bpy.data.objects['Fluid Plane']

    @property
    def fluid_controller(self):
        return bpy.data.objects['Control']

    _OWNED_OBJECTS = {'Fluid Plane', 'Control'}

    def clear_scene(self):
        for name in BlenderScene._OWNED_OBJECTS:
            obj = bpy.data.objects.get(name)
            if obj:
                bpy.data.objects.remove(obj)

    def reset_handlers(self):
        for h in bpy.app.handlers.frame_change_pre:
            bpy.app.handlers.frame_change_pre.remove(h)

    def make_fluid_plane(self, N):
        bpy.ops.mesh.primitive_grid_add(x_subdivisions=N+1, y_subdivisions=N+1)
        bpy.context.object.name = 'Fluid Plane'
        mat = bpy.data.materials.get('Fluid') or bpy.data.materials.new('Fluid')
        bpy.context.object.active_material = mat
        BlenderScene._add_dens_attr(bpy.context.object)
        return bpy.context.object

    def make_fluid_controller(self):
        bpy.ops.object.empty_add(type='SPHERE', radius=0.1)
        bpy.context.object.name = 'Control'
        return bpy.context.object

    def grid_vertices(self):
        vertices = self.fluid_plane.data.attributes['position'].data
        return [point.vector.copy() for point in vertices]

    def world_to_gridpoint(self, obj):
        grid_verts = self.grid_vertices()
        find_point = BlenderScene.get_distance(obj.location)
        closest = min(range(len(grid_verts)), key=lambda i: find_point(grid_verts[i]))
        return closest

    @staticmethod
    def get_distance(u):
        def calculate(v):
            return np.sqrt((u.x - v.x)**2 + (u.y - v.y)**2)
        return calculate

    @staticmethod
    def _add_dens_attr(obj):
        mesh = obj.data
        if 'density' not in mesh.attributes:
            mesh.attributes.new('density', type='FLOAT', domain='POINT')

'''
Handler that is called every frame of the simulation to update the density on the mesh; note that the bpy handler 
calls FluidHandler() every frame.
'''
class FluidHandler:
    def __init__(self, fs, bs):
        self.f_solver      = fs
        self.blender_scene = bs
        self.update_controller_coord()

    def __call__(self, scene, *args):
        if scene.frame_current == scene.frame_start:
            self.f_solver.reset()
            self.update_controller_coord()
        self.get_from_ui()
        density = self.f_solver.step()
        self.draw_dens(density)

    def update_controller_coord(self):
        self.controller_loc = self.blender_scene.fluid_controller.location.copy()

    def get_from_ui(self):
        self.f_solver.clear_sources()
        controller = self.blender_scene.fluid_controller
        gridpoint  = self.blender_scene.world_to_gridpoint(controller)
        dudt = (controller.location.x - self.controller_loc.x) / self.f_solver.dt
        dvdt = (controller.location.y - self.controller_loc.y) / self.f_solver.dt
        self.f_solver.inject_at_point(gridpoint, dudt, dvdt, dens=100)
        self.update_controller_coord()

    def draw_dens(self, density):
        fluid_density = self.blender_scene.fluid_plane.data.attributes['density'].data
        fluid_density.foreach_set('value', density.ravel().astype(np.float32))


FLUID_PRESETS = {
    # --- realistic ---
    "smoke":        dict(diff=0.0002,  visc=0.00001, dt=0.1),
    "ink":          dict(diff=0.0005,  visc=0.00005, dt=0.1),
    "water":        dict(diff=0.00005, visc=0.0001,  dt=0.1),
    "oil":          dict(diff=0.00002, visc=0.02,    dt=0.1),
    "honey":        dict(diff=0.00001, visc=0.3,     dt=0.1),
    "lava":         dict(diff=0.00001, visc=0.8,     dt=0.1),
    "mud":          dict(diff=0.0001,  visc=0.5,     dt=0.1),
    # --- stylised / fx ---
    "fog":          dict(diff=0.008,   visc=0.00001, dt=0.1),
    "fire":         dict(diff=0.005,   visc=0.00002, dt=0.15),
    "paint":        dict(diff=0.00003, visc=0.04,    dt=0.1),
    "nebula":       dict(diff=0.003,   visc=0.00005, dt=0.1),
    "acid":         dict(diff=0.006,   visc=0.00003, dt=0.1),
    "ghost":        dict(diff=0.004,   visc=0.00008, dt=0.1),
    "ink_explosion":dict(diff=0.001,   visc=0.0001,  dt=0.2),
    "thick_smoke":  dict(diff=0.001,   visc=0.06,    dt=0.1),
}

def choose_preset():
    names = list(FLUID_PRESETS.keys())
    print("\nAvailable fluid presets:")
    for i, name in enumerate(names):
        p = FLUID_PRESETS[name]
        print(f"  {i:>2}. {name:<16} diff={p['diff']:.5f}  visc={p['visc']:.5f}  dt={p['dt']}")
    choice = input("\nEnter preset name or number: ").strip()
    if choice.isdigit():
        return FLUID_PRESETS[names[int(choice)]]
    return FLUID_PRESETS[choice]

try:
    N      = int(input('Enter N: '))
    preset = choose_preset()
    fs     = FluidSolver(N, **preset)
    bs     = BlenderScene(N)
    f_handler = FluidHandler(fs, bs)
    bpy.app.handlers.frame_change_pre.append(f_handler)

except Exception as e:
    print(e)
