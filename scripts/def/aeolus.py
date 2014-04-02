#!/usr/bin/env python
import inc_common as ic
import parameters as ip

class Aeolus(object):
    def __init__(self):
        pass

    def obs_prepare(self, node):
        """ Pre-process aeolus observations, where
                node = position in suite definition tree
        """
        with node.family("aeolus_process") as faeolusp:
            # Convert ODB-2 to ODB-1
            tsk = faeolusp.task("odb2odb1_aeolus_l2b")

            # Level 2B processing
            if ip.LAEOLP:
                l2B = aeolus_L2B(faeolusp)
                tsk.trigger("%s == complete" % l2B)

    def aeolus_L2B(self,node):
        """ Level 2B processing, where
                node = position in suite definition tree
        """
        with node.family("l2b") as fl2B:
            fl2B.addVariables({"NPES":        1,
                               "NPOOLS_ECMA": 1,
                               "NPES_ECMA":   ip.NPES_AN,
                               "MEM":         ip.MEM_BIG_SERIAL})

            with fl2b.family("AMD_predict_orb") as famdorb:

                # Calculate predicted orbit and extract L1B data
                # Write both to ODB-2
                famdorb.task("l1b_pred_orb2odb")

                # Convert ODB-2 to ODB-1
                famdorb.task("odb2odb1_aeolus_auxmet")\
                    .trigger("l1b_pred_orb2odb == complete")

            # Retrieve AUX_MET data at predicted orbit and L1B locations
            ic.resources.jobliman(fl2b)
            fl2b.task("Aeolus_AND_ifstraj")\
                .trigger("AMD_predict_orb == complete and ../../black == complete")\
                .addVariables({"uptraj": 0,
                               "mode":   "traj",
                               "NPES":   2})

            with fl2b.family("aeolus_products") as faeolprod:

                # Create AUX_MET EE file from ODB-2
                faeolprod.task("aeolus_auxmet")\
                    .trigger("../Aeolus_AND_ifstraj == complete")

                # Run standalone L2B processor
                faeolprod.task("aeolus_l2b")\
                    .trigger("aeolus_auxmet == complete")

                # Convert L2B EE to ODB-2
                faeolprod.task("L2B_EEtoODB")\
                    .trigger("aeolus_l2b == complete")

            return fl2b

    def get_aeolus(self, node, trig):
        """ Set-up for aeolus, where
                node = position in suite definition tree
                trig = trigger list for links task
        """
        node.task("get_aeolus")
        trig.append("get_aeolus")

    def obs_fetch(self, node, trig):
        """ Fetch aeolus observations, where
                node = position in suite definition tree
                trig = trigger list for links task
        """
        with node.family("aeolus") as faeolus:
            faeolus.add(ic.resources.priority("fetch"))

            if ip.LAEOLP:
                # Fetch observations for Level 2B processing
                faeolus.task("fetchorbpre")
            else:
                # Use external Aeolus ODB-2 file
                faeolus.task("get_external_l2b_odb")
        trig.append("aeolus")
   
    def libs(self, node):
        """ Compile aeolus libraries, where
                node = position in suite definition tree
        """
        node.task("aeolus")\
            .trigger("ifs == complete")
   
    def l2c(self, node):
        """ Level 2c post-processing for aeolus, where
                node = position in suite definition tree
        """
        node.task("aeolus_l2c")\
            .trigger("fdbksave == complete")\
            .addVariables({"NPES":    1})

class Empty(Aeolus):
    def get_aeolus(self, node, trig): pass
    def obs_prepare(self, node): pass
    def obs_fetch(self, node, trig): pass
    def libs(self, node): pass
    def l2c(self, node): pass

if ip.LAEOLUS:
    inst = Aeolus()
else:
    inst = Empty()
