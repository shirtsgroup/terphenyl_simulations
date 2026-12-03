from abc import ABC, abstractclassmethod
import os
import shutil
import subprocess
from .utils import ROOT_DIR, make_path


class MDEngineWrapper:
    @abstractclassmethod
    def minimize(self):
        pass


class GromacsWrapper(MDEngineWrapper):
    """
    Gromacs wrapper for small operations that can be run without submitting
    jobs to a cluster.
    """

    def __init__(self, gromacs_exe=None, path="."):
        self.path = path
        if not os.path.exists(path):
            make_path(path)
        if gromacs_exe is not None and os.path.exists(gromacs_exe):
            self.gmx = gromacs_exe
        else:
            self.gmx = shutil.which("gmx")
            if self.gmx is None:
                self.gmx = shutil.which("gmx_mpi")

        if self.gmx is None:
            raise ModuleNotFoundError("Gromacs executable not found!")

        self.mpi = False
        if "mpi" in self.gmx:
            self.mpi = True
            self.gmx = "mpirun -np 1 " + self.gmx

    def center_configuration(self, gro_file, out_file, box_size = None):
        editconf_call = \
            self.gmx + " editconf -f " + gro_file + " -c yes" + " -o " + out_file
        if not box_size is None:
            editconf_call += " -box " + str(box_size)
        
        process = subprocess.Popen(editconf_call.split(" "))
        process.wait()

    def edit_conf(self, **kwargs):
        editconf_call = self.gmx + " editconf"
        for flag, value in kwargs.items():
            editconf_call += " -" + flag + " " + value
        process = subprocess.Popen(editconf_call.split(" "))
        process.wait()

    def trjcat(self, **kwargs):
        editconf_call = self.gmx + " trjcat"
        for flag, value in kwargs.items():
            editconf_call += " -" + flag + " " + value
        process = subprocess.Popen(editconf_call.split(" "))
        process.wait()

    def trjconv(self, inputs = [0], hide_outputs = True, **kwargs):
        stderr = None
        if hide_outputs:
            stderr = subprocess.PIPE
        
        trjconv_call = self.gmx + " trjconv"
        for flag, value in kwargs.items():
            trjconv_call += " -" + flag + " " + value
        process = subprocess.Popen(
            trjconv_call,
            shell=True,
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=stderr,
        )
        inputs = "\n".join([str(inp) for inp in inputs])
        process.communicate(inputs.encode())
        process.wait()

    def add_box(self, gro_file, box_size, out_file):
        editconf_call = (
            self.gmx
            + " editconf -f "
            + gro_file
            + " -box "
            + str(box_size)
            + " -o "
            + out_file
        )
        process = subprocess.Popen(editconf_call.split(" "))
        process.wait()

    def minimize(self, gro_file, top_file, prefix="em", mdp="em.mdp"):
        # Check for mdp file
        if not mdp in os.listdir(self.path):
            mdp = os.path.join(ROOT_DIR, "data/simulation_templates/remd/em.mdp")

        # Run gmx grompp
        grompp_call = (
            self.gmx
            + " grompp -f "
            + mdp
            + " -c "
            + gro_file
            + " -p "
            + top_file
            + " -o "
            + os.path.join(self.path, prefix)
            #          + " -maxwarn 1"
        )

        process = subprocess.Popen(grompp_call.split(" "))
        process.wait()

        # Run gmx mdrun
        mdrun_call = self.gmx + " mdrun -deffnm " + os.path.join(self.path, prefix)

        process = subprocess.Popen(mdrun_call.split(" "))
        process.wait()

    def gmx_command(self, gmx_function, cmd_line_dict, inputs = None, show_output=True):
        # Change output of STDERR to see gromacs output
        # This is good for trouble shotting
        stderr = None
        if not show_output:
            stderr = subprocess.PIPE

        gmx_call = self.gmx + " " + gmx_function + " "
        for flag in cmd_line_dict.keys():
            if "-" not in flag:
                gmx_call += "-"
            gmx_call += flag + " " + cmd_line_dict[flag] + " "
        print(gmx_call)
        process = subprocess.Popen(
            gmx_call.split(),
            text=True,
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=stderr,
        )
        if inputs is not None:
            process.communicate(input=inputs)
        process.wait()