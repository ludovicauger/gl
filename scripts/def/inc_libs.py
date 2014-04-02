#!/usr/bin/env python

import ecf as ecflow
import inc_common as ic
import parameters as ip
import aeolus
from inc_common import Variables, Trigger, Task, If
##########################
#                        #
#  Define Library class  #
#                        #
##########################

class Library(object):
    """ Library-related data and methods """

    def build_bins(self, node, trigs):
        """ Build binaries on supercomputer, where
                node = position in suite definition tree
        """
        
        with node.family("bins") as fbins:
            fbins.add(
                Trigger(trigs),
                Task("odbtools"),
                Task("b2otools").add(
                    Trigger("odbtools == complete"),
                    Variables({"MEM": ip.MEM_BIG_SERIAL})),
                Task("ifs").add(
                    Trigger("b2otools == complete")),
                If(test= ip.LOOPS,
                   then= Task("oops_ifs").add(
                             Variables({"MEM": ip.MEM_BIG_SERIAL}),
                             Trigger("b2otools == complete"))),
                Task("ssaabs").add(
                    Trigger("ifs == complete"),
                    Variables({"FSFAMILY": "surf_anal"})),
                Task("satrad"),
                Task("scat"),
                Task("satimbin"),
                If(test= ip.WAVE,
                   then= Task("wamabs")),
                If(test= ip.LCOPE,
                   then= Task("copetools")),
                Task("obstat"),
                Task("prepdata").add(
                    Trigger("b2otools == complete")))

            aeolus.inst.libs(fbins)
        return fbins

    def make_libs(self, node, trigger=None, wsmode=False):
        """ Prepare libraries, where
                node    = position in suite definition tree
                trigger = trigger for libs family
                wsmode  = True for workstation
                        = False for supercomputer
        """
        with node.family("libs") as flibs:
            if trigger != None:
                flibs.add(Trigger(trigger))
            flibs.add(Variables({"CCSUBDIR": "."}))

            if len(ip.BRANCH) == 0:
                flibs.defstatus("complete")

            taskname="p4setup_ifs"
            if wsmode:
                taskname += "ws"
            flibs.task(taskname)

            # Different libraries are compiled on workstation 
            # and supercomputer
            if wsmode:
                liblist=["ifsaux", "ifs", "odb", "obstat"]
            else:
                flibs.task("p4diff_ifs")\
                    .trigger("p4setup_ifs == complete")
                liblist=["ifsaux", "algor", "surf", "trans", "ifs",
                         "wam", "odb", "ssa", "obstat", "bl", "scat",
                         "satrad", "aeolus", "prepdata", "enkf",
                         "oasis3", "cope", "nemo"]
                if ip.LCOUPLO4:
                    liblist.append("mozart")

            with flibs.family("compile") as fcompile:
                fcompile.add(
                    Trigger(taskname + " == complete"),
                    Variables({
                            "QUICK_COMPILE": 0,
                            "Q2FAST_DEBUG":  ip.Q2FAST_DEBUG,
                            "Q2CLIENT_WS":   ip.Q2CLIENT_WS}))

                for lib in liblist:
                    flib=fcompile.family(lib)
                    flib.defstatus("complete")

                    # odb libraries have a more complicated structure
                    if lib == "odb":
                        flib.task("libodbsqlcompiler")

                        with flib.family("databases") as fdb:
                            fdb.trigger("libodbsqlcompiler == complete")
                            odblist=["CCMA", "ECMA"]
                            for odb in odblist:
                                fdb.task("lib" + odb).add(
                                    Variables({"MEM": ip.MEM_BIG_SERIAL}))

                        with flib.family("corelibs") as fcore:
                            fcore.add(Trigger(["../ifsaux/modifsaux",
                                               "../ifs/modifs"]))

                            fcore.task("modpandor").add(
                                Variables({"CCSUBDIR": "pandor/module"}))

                            fcore.task("mododb").add(
                                Trigger("modpandor == complete"),
                                Variables({"CCSUBDIR": "module"}))

                            fcore.task("libodb")\
                                .trigger("mododb == complete")

                            fcore.task("libodbdummy")\
                                .trigger("mododb == complete")

                            fcore.task("libodbmain").add(
                                Trigger(["mododb", "libodbdummy",
                                         "../../ifs/modifs"]))

                            fcore.task("libodbport").add(
                                Variables({"MEM": ip.MEM_BIG_SERIAL}),
                                Trigger(["mododb", "libodbdummy",
                                         "libodbmain",
                                         "../../ifs/modifs"]))

                    else:
                       # Some library families need triggers
                       trig = None
                       if (lib in ("algor", "surf", "bl", "scat") or
                           (lib == "ifs" and wsmode)):
                           trig = ["ifsaux/modifsaux"]
                       elif lib in ("trans", "ifs", "prepdata"):
                           trig = ["ifsaux/modifsaux", "algor/modalgor"]
                       elif lib in ("wam", "oasis3"):
                           trig = ["ifsaux/modifsaux", "ifs/modifs"]
                       elif lib in ("ssa", "satrad"):
                           trig = ["ifsaux/modifsaux", "ifs/modifs",
                                   "odb/corelibs/mododb"]
                       elif lib in ("obstat", "aeolus"):
                           trig = ["ifsaux/modifsaux", "odb/corelibs/mododb"]
                       elif lib in ("enkf"):
                           trig = ["ifsaux", "trans", "ifs"]
                       if trig is not None:
                           flib.add(Trigger(trig))

                       # Some libraries have modules
                       if lib in ("ifsaux", "algor", "surf", "ifs", "satrad"):
                           flib.task("mod" + lib).add(
                               Variables({"CCSUBDIR": "module"}))
                           if lib == "ifs" and not wsmode:
                               flib.task("libifs").add(
                                   Trigger(["modifs",
                                            "../surf/modsurf",
                                            "../satrad/modsatrad"]))
                           else:
                               flib.task("lib" + lib)\
                                   .trigger("mod" + lib + " == complete")

                       # The remaining libraries do not have modules
                       else:
                           flib.task("lib" + lib)
                           if lib == "bl":
                               flib.task("libblackdummy")

                       # Some libraries need more memory
                       if lib in ("obstat", "satrad", "ifs"):
                           flib.add(Variables({"MEM": ip.MEM_BIG_SERIAL}))
        return flibs

    def make_oopsLibs(self, node, trigger1=None, trigger2=None):
        """ Prepare OOPS libraries, where
                node     = position in suite definition tree
                trigger1 = trigger for oops compile family
                trigger2 = trigger for oopsifslib task
        """
        with node.family("oops") as foops:
            if trigger1 != None:
                foops.add(Trigger(trigger1))
            foops.task("oopslib")

            trig_oopsifs = ["oopslib"]
            if trigger2 != None:
                trig_oopsifs.append(trigger2)
            foops.task("oopsifslib").add(Trigger(trig_oopsifs))

        return foops

    def ws_build(self, node):
        """ Prepare libraries and build binaries on workstation, where
                node = position in suite definition tree
        """

        with node.family("buildws") as fbuildws:
            links_trig = []
            fbuildws.add(ic.resources.onws(),

                         Trigger("libs == complete"),

                         If(test= ip.LDIAGS_ERA,
                            then= Task("setupws")))

            # Prepare libraries 
            links_trig.append(self.make_libs(fbuildws,wsmode=True))

            fbuildws.task("linksws").add(
                Trigger(links_trig))

            with fbuildws.family("binsws") as fbinsws:
                fbinsws.trigger("linksws == complete")
                fbinsws.task("obstat")
                fbinsws.task("perltools")
                if ip.LMACC:
                    fbinsws.task("pytools")

            fbuildws.task("remove_wsclient").add(
                Trigger("binsws == complete"))

            return fbuildws

class LibraryOD(Library):
    """ emos does not compile IFS so far """

    def make_libs(self, node, trigger=None, wsmode=False):
        return None

    def make_oopsLibs(self, node, trigger1=None, trigger2=None):
        return None

    def ws_build(self, node):
        return None
