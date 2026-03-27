import h5py
import numpy as np

# -----------------------------
# Load data
# -----------------------------
data = np.loadtxt("data_axisym.txt", skiprows=1)

# IMPORTANT: match your file column order here
# If your file is: x y z rho_ns rho_disk -> use the next two lines
x, y, z = data[:, 0], data[:, 1], data[:, 2]
rho_ns   = data[:, 3]
rho_disk = data[:, 4]

# If instead your file is: x y z rho_disk rho_ns, swap them:
# rho_disk = data[:, 3]
# rho_ns   = data[:, 4]

# -----------------------------
# Build grid axes + shape
# -----------------------------
x_unique = np.unique(x)
y_unique = np.unique(y)
z_unique = np.unique(z)

grid_shape = (len(x_unique), len(y_unique), len(z_unique))

print("Max rho_disk:", np.max(rho_disk), "Max rho_ns:", np.max(rho_ns))
print("Grid shape:", grid_shape)

# -----------------------------
# Reshape raw densities
# -----------------------------
density_grid_disk = rho_disk.reshape(grid_shape)
density_grid_ns   = rho_ns.reshape(grid_shape)

# -----------------------------
# Normalized + log-normalized (each normalized by its own max)
# -----------------------------
rho_disk_max = np.max(rho_disk)
rho_ns_max   = np.max(rho_ns)

rho_disk_norm = rho_disk / rho_disk_max
rho_ns_norm   = rho_ns / rho_ns_max

# avoid log10(0)
rho_disk_log_norm = np.log10(rho_disk_norm )
rho_ns_log_norm   = np.log10(rho_ns_norm)

# reshape normalized fields
density_grid_disk_norm     = rho_disk_norm.reshape(grid_shape)
density_grid_ns_norm       = rho_ns_norm.reshape(grid_shape)
density_grid_disk_log_norm = rho_disk_log_norm.reshape(grid_shape)
density_grid_ns_log_norm   = rho_ns_log_norm.reshape(grid_shape)

# -----------------------------
# Write HDF5
# -----------------------------
output_path = "plot_data_axisym_norm.h5"

with h5py.File(output_path, "w") as hdf:
    # attributes
    hdf.attrs["grid_type"] = "structured"
    hdf.attrs["x_range"] = (x_unique[0], x_unique[-1])
    hdf.attrs["y_range"] = (y_unique[0], y_unique[-1])
    hdf.attrs["z_range"] = (z_unique[0], z_unique[-1])
    hdf.attrs["refinement_levels"] = 1

    # raw densities
    hdf.create_dataset("rho_disk", data=density_grid_disk, dtype="f4")
    hdf.create_dataset("rho_ns",   data=density_grid_ns,   dtype="f4")

    # normalized densities
    hdf.create_dataset("rho_disk_norm", data=density_grid_disk_norm, dtype="f4")
    hdf.create_dataset("rho_ns_norm",   data=density_grid_ns_norm,   dtype="f4")

    # log normalized densities
    hdf.create_dataset("rho_disk_log_norm", data=density_grid_disk_log_norm, dtype="f4")
    hdf.create_dataset("rho_ns_log_norm",   data=density_grid_ns_log_norm,   dtype="f4")

    # coordinate axes
    hdf.create_dataset("x", data=x_unique, dtype="f4")
    hdf.create_dataset("y", data=y_unique, dtype="f4")
    hdf.create_dataset("z", data=z_unique, dtype="f4")

print("File saved as:", output_path)

# -----------------------------
# Quick check
# -----------------------------
with h5py.File(output_path, "r") as hdf:
    print("File contents:")
    for key in hdf.keys():
        print(f"{key}: {hdf[key].shape}, dtype={hdf[key].dtype}")