# --- Imports ---
import numpy as np
import matplotlib.pyplot as plt
import dedalus.public as d3
from scipy.sparse.linalg import LinearOperator, gmres
from mpi4py import MPI
import logging
logger = logging.getLogger(__name__)
import h5py # HDF5 file manipulation
logging.disable(logging.CRITICAL)   # put this at the very top

# --- Parameters ---
L = 2*np.pi
nx = 32
nu = 0.029924
dt_nominal = 0.001
timestepper = d3.RK443
dealias = 1
dtype = np.float64

# Take initial guess from matlab solution
data = h5py.File('u_grid_32x32_1.h5','r')
datau = np.array(data.get('/u_real'))



# --- Define coordinate, distributor, and basis ---
xcoord = d3.Coordinate('x')
dist = d3.Distributor(xcoord, dtype=dtype)
xbasis = d3.RealFourier(xcoord, size=nx, bounds=(0, L), dealias=dealias)






# --- RHS operator of KS equation ---
def RHS_ev(u_b):
    ux = d3.Differentiate(u_b, xcoord)
    uxx = d3.Differentiate(ux, xcoord)
    uxxx = d3.Differentiate(uxx, xcoord)
    uxxxx = d3.Differentiate(uxxx, xcoord)
    F_u = (2*u_b*ux - uxx - nu*uxxxx).evaluate()
    return F_u

# --- Linear operator ---
def Linear_op(u_b, u_p):
    ux = d3.Differentiate(u_b, xcoord)
    u_px = d3.Differentiate(u_p, xcoord)
    u_pxx = d3.Differentiate(u_px, xcoord)
    u_pxxx = d3.Differentiate(u_pxx, xcoord)
    u_pxxxx = d3.Differentiate(u_pxxx, xcoord)
    L_u = (2*u_p*ux + 2*u_b*u_px - u_pxx - nu*u_pxxxx).evaluate()
    return L_u

# function for Phi
def phi(array_in, T):
    # Reusable field and operators for phi()
    u_phi = dist.Field(name='u_phi', bases=xbasis)
    dx = lambda A: d3.Differentiate(A, xcoord)

    # Build the IVP *once* (no new Distributor/Coordinate/Basis here)
    problem_phi = d3.IVP([u_phi], namespace={'u': u_phi, 'dx': dx, 'nu': nu})
    problem_phi.add_equation("dt(u) + dx(dx(u)) + nu*dx(dx(dx(dx(u)))) = 2*u*dx(u)")

    # 1) set initial condition on the reusable field
    u_phi['g'] = np.asarray(array_in, dtype=dtype).reshape(u_phi['g'].shape)

    # 2) build a fresh solver from the prebuilt problem
    solver = problem_phi.build_solver(timestepper)

    # 3) integrate exactly to T
    num_steps = max(1, int(T / dt_nominal))
    dt = T / num_steps
    for _ in range(num_steps):
        solver.step(dt)

    out = np.array(u_phi['g'], copy=True).ravel()



    return out

# Define dphi_dx*delta_x with frechet derivative
# delta_x is unknown. We are defining the action of the operator dphi/dx on delta_x
def dphi_dx_delta_x(u, T, delta_x):
    '''
    Compute the Frechet derivative of phi with respect to x, applied to delta_x.
    dphi/dx * delta_x = (phi(u + epsilon*delta_x, T) - phi(u, T)) / dx
    where epsilon is a small perturbation parameter.

    '''
    epsilon = 1e-5
    phi_plus = phi(u + epsilon * delta_x, T)
    phi_minus = phi(u, T)
    return (phi_plus - phi_minus) / epsilon
    # return (phi(u + delta_x, dx) - phi(u, dx)) / delta_x

# ---- Helpers: field <-> vector, inner product ----
def flatten_field(f):
    return np.array(f['g'], copy=False).ravel()

def field_like(vec):
    f = dist.Field(name='tmp', bases=xbasis)
    f['g'] = np.asarray(vec, dtype=dtype).reshape(f['g'].shape)
    return f

def inner_product(a_vec, b_vec):
    # a_vec, b_vec are 1D vectors on the same grid
    return (L/nx) * np.dot(a_vec, b_vec)

# ---- KS RHS as a vector function f(u) ----
def f_of_u_vec(u_vec):
    u = field_like(u_vec)
    F = RHS_ev(u)                 # Dedalus Field using your RHS_ev
    return flatten_field(F)

# ---- Residual and constraint ----
def residual_vec(u0_vec, T):
    return phi(u0_vec, T) - u0_vec

def constraint_scalar(u0_vec):
    # phase condition: <f(x0), x0> = 0
    return inner_product(f_of_u_vec(u0_vec), u0_vec)

# ---- Block matvec for the augmented Jacobian ----
def make_block_matvec(u0_vec, T):
    phi_T = phi(u0_vec.reshape(nx,1), T).ravel()  # reuse within matvec

    def matvec_block(w):
        # w = [v; tau] where v is size N, tau is scalar (delta T)
        v = w[:-1]
        tau = w[-1]

        # (dphi/dx0) v  via finite-difference Frechet derivative
        dphi_v = dphi_dx_delta_x(u0_vec.reshape(nx,1), T, v.reshape(nx,1)).ravel()

        # top block: (dphi/dx0 - I) v + tau * f(phi_T)
        top = dphi_v - v + tau * f_of_u_vec(phi_T)

        # bottom scalar: < f(x0), v >
        bottom = inner_product(f_of_u_vec(u0_vec), v)

        return np.hstack([top, bottom])
    return matvec_block

# ---- Newton–GMRES loop for PO ----
from scipy.sparse.linalg import LinearOperator, gmres

# Initial guesses:
x = dist.local_grid(xbasis)
# # plot to check which slice to take
# plt.figure()
# plt.plot(x, datau[0,:])
# plt.show()
# u0 = 2*np.sin(2*np.pi*x/L).ravel()          # size N vector
u0 = datau[0,:].ravel()                     # from matlab solution
T  = 0.87                                    # example period guess

newton_tol   = 1e-10
newton_maxit = 20000
gmres_rtol   = 1e-10
gmres_maxit  = 5
damping      = 1
residual = []
for it in range(newton_maxit):
    R  = residual_vec(u0, T)                  # size N
    #c  = constraint_scalar(u0)                # scalar
    rhs = -np.hstack([R, 0])                  # size N+1

    residual.append(np.linalg.norm(R)/np.linalg.norm(u0))
    print(f"[PO-Newton {it}] ||R|| = {residual[-1]:.3e}, T = {T:.10f}")
    if residual[-1] < newton_tol:
        print("PO converged")
        break
    if residual[-1] < 1e-7:
        with h5py.File('KS_PO_NR_Result_1e-7.h5', 'w') as f:
            f.create_dataset('u0', data=u0)
            f.create_dataset('T', data=T)
            f.create_dataset('residual', data=np.array(residual))
    if residual[-1] < 1e-8:
        with h5py.File('KS_PO_NR_Result_1e-8.h5', 'w') as f:
            f.create_dataset('u0', data=u0)
            f.create_dataset('T', data=T)
            f.create_dataset('residual', data=np.array(residual))
    if residual[-1] < 1e-9:
        with h5py.File('KS_PO_NR_Result_1e-9.h5', 'w') as f:
            f.create_dataset('u0', data=u0)
            f.create_dataset('T', data=T)
            f.create_dataset('residual', data=np.array(residual))

    # Build matrix-free LinearOperator of size (N+1)x(N+1)
    N = u0.size
    matvec_block = make_block_matvec(u0, T)
    A = LinearOperator(shape=(N+1, N+1), dtype=dtype, matvec=matvec_block)

    # Solve for [delta_x; delta_T]
    gmres_hist = []
    def cb(res):
        gmres_hist.append(res)
        if len(gmres_hist) % 5 == 0:
            print(f"  GMRES iter {len(gmres_hist)}: relres ~ {res:.2e}")

    sol, info = gmres(A, rhs, rtol=gmres_rtol, atol=1e-10, maxiter=gmres_maxit, callback=cb)
    print(f"  GMRES done: iters={len(gmres_hist)}, info={info}")

    delta_x = sol[:-1]
    delta_T = sol[-1]

    # Damped update
    u0 = u0 + damping * delta_x
    T  = T  + damping * float(delta_T)


# u0 in a .h5 file
with h5py.File('KS_PO_NR_Result.h5', 'w') as f:
    f.create_dataset('u0', data=u0)
    f.create_dataset('T', data=T)
    f.create_dataset('residual', data=np.array(residual))


# After convergence, plot the periodic orbit initial condition
plt.figure(figsize=(8,4))
plt.plot(x, u0.reshape(nx,1))
plt.xlabel('x'); plt.ylabel('u0(x)')
plt.title(f'Periodic orbit initial state, T ≈ {T:.6f}')
plt.grid(True); plt.tight_layout(); plt.show()
