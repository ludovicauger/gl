#!/usr/bin/env python

import inc_common as ic
import parameters as ip
import aeolus
from inc_common import Trigger, Task, Variables, If, Late, InLimit
# Define module data

#########################################
#                                       #
# Define all possible observation types #
#                                       #
#########################################

# Conventional data
conventionalObs = ["conv"]

# Surface observations
surfaceObs = ["ims", "synrg"]

# Satellite-derived temperature and wind observations
satTempWindObs = ["satob", "gpsro", "scatt"]

# Microwave sounders
microwaveSounderObs = ["msu", "amsua", "amsua_allsky", "amsub", "mwts", "mhs",
                       "mwhs", "atms"]

# Microwave imagers
microwaveImagerObs = ["ssmi", "ssmis", "tmi", "amsre", "amsr2", "windsat",
                      "mwri"]

# Infrared sounders
infraredSounderObs = ["geos", "vtpr1", "vtpr2", "ssu", "hirs", "iras"]

# Hyperspectral infrared
hyperSpectralInfraredObs = ["airs", "iasi", "cris"]

# Radar
radarObs = ["ralt", "nexrad", "smos"]

# Derived products
derivedProductsObs = ["meris", "resat", "resatak"]

# Experimental
experimentalObs = ["aeolus", "simulobs"]

####################################################################
#                                                                  #
# Geostationary satellite ids (used by satellite image simulation) #
#                                                                  #
####################################################################

#          MET7  MET10  MTSAT2  GOES15  GOES13
geosIds = [54,   57,    172,    259,    257]

########################
#                      #
# Define BUFR subtypes #
#                      #
########################

satobs = "82 83 87"
bufr_subtypes = { "satobs":       satobs,
                  "aeolus":       "251",
                  "notconv":      "85 " + satobs,
                  "notsurf_conv": "142 143 144 145 85 " + satobs,
                  "atovs":        "54 55",
                  "airs":         "57",
                  "ssmi":         "55 127",
                  "ssmis":        "49",
                  "amsre":        "59",
                  "amsr2":        "60",
                  "tmi":          "129",
                  "scatt":        "122 135 137 139",
                  "gemsak":       "209 216 217",
                  "ozone":        "205 206 207 208 215",
                  "geos":         "189 89 76 77 78 190",
                  "gpsro":        "250",
                  "iasi":         "240",
                  "meris":        "212",
                  "vass":         "154",
                  "mwri":         "153",
                  "windsat":      "156",
                  "smos":         "203",
                  "nexrad":       "125",
                  "atms":         "201",
                  "cris":         "202",
                  "ralt":         "220 221",
                  "ims":          "165",
                  "synrg":        "126",
                }

############################
#                          #
# Define Observation class #
#                          #
############################

class Observations(object):
    """ Observation-related data and methods """

    def __init__(self):
        self.obs_setlists()

    def archive_odb(self, node, streamClass):
        """ Archive ODBs, where
                node        = position in suite definition tree
                streamClass = class for current stream
        """
        with node.family("archive_odb") as farchodb:
            farchodb.add(
                ic.resources.joblim("archive_odb"),
                ic.resources.priority("store"),)

            # Only archive monitor-only observation types in
            # stream "lwda"
            if ip.LMONITORING and streamClass.stream != "lw":
                 obs_list = self.obs_reduced_list
            else:
                 obs_list = self.obsgrp_list

            for obsgrp in obs_list:
                if obsgrp in self.obsgrp_allsky_list:
                    allsky_obsgrp=1
                else:
                    allsky_obsgrp=0
                farchodb.task("archive_" + obsgrp).add(
                    Variables({"ALLSKY_OBSGRP": allsky_obsgrp}))
            return farchodb

    def archive_prepare(self, node, streamClass):
        """ Prepare to archive ODBs, where
                node        = position in suite definition tree
                streamClass = class for current stream
        """

        with node.family("archive_prepare") as farchprep:
            farchprep.add(
                ic.resources.joblim("archive_prepare"),
                ic.resources.priority("store"))

            if ip.OD_MODE: #  and "eda" in node.fullname():
                farchprep.add(Variables(NPES= 8))

            # Only archive monitor-only observation types in
            # stream "lwda"
            if ip.LMONITORING and streamClass.stream != "lw":
                 obs_list = self.obs_reduced_list
            else:
                 obs_list = self.obsgrp_list

            for obsgrp in obs_list:
                if obsgrp in self.obsgrp_allsky_list:
                    allsky_obsgrp=1
                else:
                    allsky_obsgrp=0
                tsk = farchprep.task("convert_" + obsgrp).add(
                    If(test= allsky_obsgrp==1,
                       then= Variables(ALLSKY_OBSGRP= allsky_obsgrp)))
                if obsgrp in [ "smos", "amsua", "iasi" ]:
                    tsk.add(Variables({"THREADS": 2}))
                elif obsgrp in ["scatt"]: #  and "eda" in node.fullname():
                    tsk.add(Variables({"THREADS": 4}))

            return farchprep

    def _bufrToOdb(self, node, streamClass):
        """ Generate ODBs from BUFR data, where
                node        = position in suite definition tree
                streamClass = class for current stream
        """
        # SENSOR -1 added for comparison, shall be removed then while inherited from parent
        obsgrps = {
            "conv":         {"SUBTYPES_EXCLUDE": "notconv",
                             "NPES":             2*ip.NPES_MKCMA},
            "ims":          {"SUBTYPES_INCLUDE": "ims",
                             "THINFAC":          36},
            "satob":        {"SUBTYPES_INCLUDE": "satobs",
                             "SENSOR": -1,
                             "NPES":             2*ip.NPES_MKCMA},
            "hirs":         {"SENSOR":           0,
                             "SUBTYPES_INCLUDE": "atovs",
                             "NPOOLS_ECMA":      "$((2* %NPOOLS%))",
                             "NPES_ECMA":        "$((2* %NPES_AN%))",
                             "NPES":             2*ip.NPES_MKCMA,
                             },
            "msu":          {"SENSOR":           1,
                             "SUBTYPES_INCLUDE": "atovs"},
            "ssu":          {"SENSOR":           2,
                             "SUBTYPES_INCLUDE": "atovs"},
            "amsua":        {"SENSOR":           3,
                             "SUBTYPES_INCLUDE": "atovs",
                             "NPES":             2*ip.NPES_MKCMA},
            "amsua_allsky": {"SENSOR":           3,
                             "SUBTYPES_INCLUDE": "atovs"},
            "amsub":        {"SENSOR":           4,
                             "SUBTYPES_INCLUDE": "atovs"},
            "vtpr1":        {"SENSOR":           7,
                             "SUBTYPES_INCLUDE": "atovs"},
            "vtpr1":        {"SENSOR":           8,
                             "SUBTYPES_INCLUDE": "atovs"},
            "mhs":          {"SENSOR":           11,
                             "SUBTYPES_INCLUDE": "atovs"},
            "atms":         {"SENSOR":           19,
                             "SUBTYPES_INCLUDE": "atms",
                             "NPES":             4*ip.NPES_MKCMA},
            "cris":         {"SENSOR":           27,
                             "SUBTYPES_INCLUDE": "cris",
                             "NPOOLS_ECMA":      "$((2* %NPOOLS%))",
                             "NPES_ECMA":        "$((2* %NPES_AN%))",
                             "NPES":             4*ip.NPES_MKCMA,
                             },
            "mwts":         {"SENSOR":           40,
                             "SUBTYPES_INCLUDE": "vass"},
            "mwhs":         {"SENSOR":           41,
                             "SUBTYPES_INCLUDE": "vass"},
            "iras":         {"SENSOR":           42,
                             "SUBTYPES_INCLUDE": "vass"},
            "ssmi":         {"SENSOR":           6,
                             "SUBTYPES_INCLUDE": "ssmi"},
            "ssmis":        {"SENSOR":           10,
                             "SUBTYPES_INCLUDE": "ssmis"},
            "amsre":        {"SENSOR":           17,
                             "SUBTYPES_INCLUDE": "amsre"},
            "amsr2":        {"SENSOR":           63,
                             "SUBTYPES_INCLUDE": "amsr2"},
            "tmi":          {"SENSOR":           9,
                             "SUBTYPES_INCLUDE": "tmi"},
            "mwri":         {"SENSOR":           43,
                             "SUBTYPES_INCLUDE": "mwri"},
            "windsat":      {"SUBTYPES_INCLUDE": "windsat",
                             "SENSOR": -1,
                             },
            "scatt":        {"SUBTYPES_INCLUDE": "scatt", "SENSOR": -1,
                             "NPES":             2*ip.NPES_MKCMA},
            "resat":        {"SUBTYPES_INCLUDE": "ozone",
                             "SENSOR": -1,},
            "resatak":      {"SUBTYPES_INCLUDE": "gemsak"},
            "aeolus":       {"SUBTYPES_INCLUDE": "aeolus"},
            "geos":         {"SUBTYPES_INCLUDE": "geos",
                             "SENSOR": -1,
                             "NPES":             2*ip.NPES_MKCMA},
            "airs":         {"SENSOR":           11,
                             "SUBTYPES_INCLUDE": "airs",
                             "NPOOLS_ECMA":      "$((2* %NPOOLS%))",
                             "NPES_ECMA":        "$((2* %NPES_AN%))",
                             "NPES":             4*ip.NPES_MKCMA,
                             },
            "iasi":         {"SENSOR":           993,
                             "SUBTYPES_INCLUDE": "iasi",
                             "NPOOLS_ECMA":      "$((2* %NPOOLS%))",
                             "NPES_ECMA":        "$((2* %NPES_AN%))",
                             "NPES":             4*ip.NPES_MKCMA,
                             },
            "gpsro":        {"SUBTYPES_INCLUDE": "gpsro",
                             "SENSOR": -1, },
            "meris":        {"SUBTYPES_INCLUDE": "meris",
                             "SENSOR": -1,},
            "smos":         {"SENSOR":           18,
                             "SUBTYPES_INCLUDE": "smos",
                             "NPOOLS_ECMA":      "$((2* %NPOOLS%))",
                             "NPES_ECMA":        "$((2* %NPES_AN%))"},
            "nexrad":       {"SUBTYPES_INCLUDE": "nexrad",
                             "SENSOR": -1,},
            "synrg":        {"SUBTYPES_INCLUDE": "synrg",},
            "ralt":         { "SENSOR": -1, 
                              "SUBTYPES_INCLUDE": "ralt", },
           }

        if ip.OD_MODE:
            for obs in ["hirs", "cris", "airs", "iasi", "smos", ]:
                obsgrps[obs]["NPOOLS_ECMA"] = "$((2* %NPES_AN%))"
                obsgrps[obs]["NPES_ECMA"] =   "$((2* %NPES_AN%))"
                if obs == "iasi":
                    obsgrps[obs]["NPES"] =   64
                elif obs == "hirs":
                    obsgrps[obs]["NPES"] =   16

        path = node.fullname()

        # Define tasks
        with node.family("bufr2odb") as fbufr2odb:
            fbufr2odb.add(
                Trigger("cleanodb == complete"),
                If(test= ip.OD_MODE,
                   then= Variables(NPOOLS_ECMA=      "%NPES_AN%",
                                   NPES_ECMA=        "%NPES_AN%"),
                   otow= Variables({"NPOOLS_ECMA":   "$(( %NPOOLS% ))",
                                    "NPES_ECMA":        ip.NPES_AN,})),
                ic.resources.joblim("cma"),
                Variables({"THINFAC":          1,
                           "SENSOR":           -1,
                           "REBALANCE":        1,
                           "SUBTYPES_INCLUDE": "",
                           "SUBTYPES_EXCLUDE": ""}),)

            # Only convert monitor-only observation types in
            # stream "lwda"
            if ip.LMONITORING and streamClass.stream != "lw":
                 obs_list = self.obs_reduced_list
            else:
                 obs_list = self.obsgrp_list

            b2o_list = []
            b2o_list += obs_list
            if "ralt" in b2o_list and not ip.OD_MODE: # emos has ralt ???
                b2o_list.remove("ralt")

            for obsgrp in b2o_list:
                tsk = fbufr2odb.task("b2o_" + obsgrp)
                for key, item in obsgrps[obsgrp].items():
                    if key in ("SUBTYPES_INCLUDE", "SUBTYPES_EXCLUDE"):
                        tsk.add(Variables(key, bufr_subtypes[item]))
                    else:
                        tsk.add(Variables(key, item))

                if (obsgrp == "satob" and
                    (ip.LCALC_PSBIAS or ip.LCALC_RSTRHBIAS)):
                    tsk.trigger("b2o_conv == complete")
                tsk.add(ic.DefcompleteIf(obsgrp == "ralt" and ip.OD_MODE))

    def cope(self, node):
        """ Continuous observation processing, where
                node = position in suite definition tree
        """

        with node.family("cope") as fcope:
            with fcope.family("odb1odb2") as fodb1odb2:
                fodb1odb2.add(Variables({"NPES":  1}))

                for obsgrp in self.obsgrp_cope_list:
                   fodb1odb2.task("odb1odb2_" + obsgrp).add(
                       Trigger("../../makeodb/bufr2odb/b2o_%s == complete"
                               % obsgrp))

            fcope.add(Variables({"NPES": 16}))
            for obsgrp in self.obsgrp_cope_list:
                fcope.task("cope_" + obsgrp).add(
                    Trigger("odb1odb2/odb1odb2_%s == complete" % obsgrp))

            with fcope.family("odb2odb1") as fodb2odb1:
                fodb2odb1.add(Variables({
                        "NPES":        1,
                        "NPOOLS_ECMA": "%NPOOLS%",
                        "NPES_ECMA":   "%NPES_AN%",
                        "MEM":         ip.MEM_BIG_SERIAL}))

                for obsgrp in self.obsgrp_cope_list:
                    fodb2odb1.task("odb2odb1_" + obsgrp).add(
                        Trigger("../cope_%s == complete" % obsgrp))

            aeolus.inst.obs_prepare(fcope)

    def makeodb(self, node, streamClass):
        """ Define tasks to make ODBs, where
                node        = position in suite definition tree
                streamClass = class for current stream
        """

        with node.family("makeodb") as fmakeodb:
            fmakeodb.add(
                ic.resources.priority("fetch"),
                Task("cleanodb"))

            # Construct ODBs from BUFR data
            self._bufrToOdb(fmakeodb, streamClass)

            if ip.WAVE:
                tsk = fmakeodb.task("odb2odb1_ralt").add(
                    Trigger("cleanodb == complete"),
                    Variables({"NPOOLS_ECMA": "%NPOOLS%",
                               "NPES_ECMA":   "%NPES_AN%"}),
                    ic.resources.joblim("cma"))
                if ip.OD_MODE: # overwrite
                    tsk.add(Variables(NPOOLS_ECMA= "%NPES_AN%"))

            fmakeodb.task("mergeodb_2m").add(
                Variables(CPUTIME=2500),
                Trigger("bufr2odb/b2o_conv == complete"),
                ic.resources.joblim("cma"))

            if ip.LNESDISIMS:
                fmakeodb.task("mergeodb_snow").add(
                    Variables(CPUTIME=2500),
                    Trigger(["bufr2odb/b2o_conv", "bufr2odb/b2o_ims"]),
                    ic.resources.joblim("cma"))

            if ip.LSEKF:
                tsk = fmakeodb.task("mergeodb_sekf").add(
                    Trigger("bufr2odb == complete"),
                    ic.resources.joblim("cma"))

    def obs_fetch(self, node, fam, streamClass, trig=None):
        """ Define tasks to fetch observations, where
                node        = position in suite definition tree
                fam         = name of stream/time family
                streamClass = class for current stream
                trig        = additional trigger for ens_fetch_fields
            return list of triggers
        """

        node.task("fetchobs").add(
            ic.resources.priority("fetch"))
        node.task("fetchmars").add(
            ic.resources.priority("fetch"))
        log_trig = ["fetchobs", "fetchmars"]

        # For ensemble data assimilation, fetch reference fields
        log_trig.append(streamClass.obs_fetch_fields(node, fam, trig))

        aeolus.inst.obs_fetch(node, log_trig)

        return log_trig

    def obs_prepare(self, node, trig=None):
        """ Define tasks for observation pre-processing, where
                node = position in suite definition tree
        """

        with node.family("prepare_obs") as fpreobs:

            preobs_trig = []
            if trig is not None: preobs_trig.append(trig)

            if ip.REPEAT_SCOPE == "stream" and ip.CATCHUP_MODE: 
                preobs_trig.append("fetchobs")

            fpreobs.add(Trigger(preobs_trig))

            if len(self.sat_instr) > 0:
                maxtask=16
                fpreobs.add(
                    Variables({"MAXTASK": maxtask,
                               "CPUTIME": ip.CPUTIME_1CRAD}),
                    Task("pre1crad_prepare").add(
                        Variables({"mode": "1crad"})))

                for instr in self.sat_instr:
                    if instr != "iasi" :
                        fpreobs.task("pre1crad_" + instr).add(
                            Trigger("pre1crad_prepare == complete"))
                    elif ip.LFULL_IASI:
                        iasi = "pre1crad_iasi"
                        fpreiasi = fpreobs.family(iasi).add(
                            Trigger("pre1crad_prepare == complete"),
                            ic.resources.joblim(iasi))
                        for itask in range(1,3):
                            fpreiasi.task(iasi + "_split_%d" % itask).add(
                                Variables({"TASKNO": itask}))
                            
                        for itask in range(1,maxtask+1):
                            fpreiasi.task(iasi + "_%d" % itask).add(
                                Variables({"TASKNO": itask}),
                                Trigger([iasi + "_split_1",
                                         iasi + "_split_2"]))

            if ip.LCONV or ip.LSATOB:
                fpreobs.task("preobs").add(
                    Variables({"mode":    "not1crad",
                               "CPUTIME": 1000}))

            if ip.LMWIMG:
                with fpreobs.family("premwimg") as fmwimg:
                    fmwimg.add(Variables({"MEM": ip.MEM_BIG_SERIAL}))
                    for mwimg in self.mwimg_instr :
                        fmwimg.task("premwimg_" + mwimg)

            if ip.WAVE:
                fpreobs.task("preobs_wave").add(
                    Variables({"MEM":     ip.MEM_BIG_SERIAL,
                               "CPUTIME": 1000,
                               "mode":    "wave"}),
                    If(test= ip.REPEAT_SCOPE == "stream",
                       then= Trigger("../../../make/wconst == complete")))

            for sat in ["geos", "scat", "gbrad"]:
                if ip.__dict__["L" + sat.upper()]:
                    fpreobs.task("pre" + sat).add(
                        Variables({"MEM": ip.MEM_BIG_SERIAL}))

            if ip.LREO3:
                fpreobs.task("prereo3").add(
                    Variables({"MEM": ip.MEM_LARGE_SERIAL}))

            if ip.LSMOS:
                fpreobs.task("presmos").add(
                    ic.joblim(16, 1, 1500))

            return fpreobs

    def obs_setlists(self):
        """ Use run-time configuration from module parameters.py to 
            set observation lists for this run:
          
            obsgrp_list[] - list of all Observation Data Base (ODB) types
            obs_reduced_list[] - list of ODB types but with monoitoring-only
                                 types excluded
            obsgrp_cope_list[] - list of Continuous Observation Processing
                                 (COPE) ODB types
            mwimg_instr[] - list of microwave imagers
            obsgrp_allsky_list[] - list of allsky ODB types
            sat_instr[]   - list of satellite instruments for pre-screening
        """

        obsList = (conventionalObs + surfaceObs + satTempWindObs + 
                   microwaveSounderObs + microwaveImagerObs + 
                   infraredSounderObs + hyperSpectralInfraredObs +
                   radarObs + derivedProductsObs +
                   experimentalObs)

        # Define list of ODB types
        if ip.LVAR_ONE_OBS:
            self.obsgrp_list = ["NO OBSERVATIONS"]
        else:
            self.obsgrp_list = []
            switches = { "ims":                "LNESDISIMS",
                         "synrg":              "LSYNOP_RGG",
                         "scatt":              "LSCAT",
                         "resat" :             "LREO3",
                         "resatak":            "LREO3",
                         "aeolus_md_nadir":    "LAEOLUS",
                         "aeolus_md_offnadir": "LAEOLUS",
                         "ralt":               "WAVE",
                         "simulobs":           "LSIMULODB",
                        }

            for obs in obsList:
                if obs == "resatak" and not ip.LMACC:
                    continue

                if obs in switches.keys():
                    switch = switches[obs]
                else:
                    switch = "L" + obs.upper()

                if switch in ip.__dict__.keys():
                    if ip.__dict__[switch]:
                        self.obsgrp_list.append(obs)
                else: print "Unknown observation type: %s" % obs

        # Define list of ODB types, but with monitoring-only types
        # excluded
        self.obs_reduced_list = []
        self.obs_reduced_list.extend(self.obsgrp_list)
        if ip.LMONITORING:
            monitor_list = ip.OBS_MONITORING.lower().split('/')
            for type in monitor_list:
                self.obs_reduced_list.remove(type)

        # Define list of COPE ODB types
        self.obsgrp_cope_list = []
        if ip.LCONV and ip.LCOPE:
            self.obsgrp_cope_list = ["conv"]

        # Define list of microwave imagers
        self.mwimg_instr = []
        for obs in microwaveImagerObs:
            if ip.__dict__["L" + obs.upper()]:
                self.mwimg_instr.append(obs)

        # Define list of allsky ODB types
        self.obsgrp_allsky_list = []
        self.obsgrp_allsky_list += self.mwimg_instr
        if ip.LAMSUA_ALLSKY:
            self.obsgrp_allsky_list.append("amsua_allsky")

        # Define list of satellites for pre-screening
        self.sat_instr = []
        sat_list = (hyperSpectralInfraredObs + infraredSounderObs +
                    microwaveSounderObs)
        sat_list.remove("geos")
        sat_list.remove("amsua_allsky")
        for obs in sat_list:
            if ip.__dict__["L" + obs.upper()]:
                self.sat_instr.append(obs)

    def obstat(self, node, obstat_trigger, streamClass):
        """ Observation departure statistics, where
                node           = position in suite definition tree
                obstat_trigger = trigger for obstat
                streamClass    = class for current stream
        """

        fname = "obstat1"
        if ip.OD_MODE:
            if "38r2" in ic.selection(): fname = "obstat_all"
            if ip.COMPAT and ic.selection() in ("o", "eda"):
                fobstat1 = node
        fobstat1 = node.family(fname).add(
                    Trigger(obstat_trigger))

        with fobstat1.family("obstat") as fobstat:
            fobstat.add(ic.joblim(1, ip.THREADS_MKCMA, 2000))
            self.obstat_run(fobstat, streamClass)

        fobstat1.add(
            If(test= ip.OD_MODE and ip.ENDANENS==0, 
               then= Task("sync_rstrhbias").add(
                    ic.resources.joblim("sync_rstrhbias"))),
            Task("obstat_merge").add(
                ic.resources.joblim("obstat_merge"),
                Trigger("obstat==complete")))

        with fobstat1.family("obstat_archive") as fobstarch:
                fobstarch.add(
                    Trigger("obstat==complete"),
                    ic.resources.joblim("obstat_archive"),
                    Variables(MEM= 812,
                              PRIORITY= 71,),)
                self.obstat_archive(fobstarch, streamClass)

        return fobstat1

    def obstat_archive(self, node, streamClass):
        """ Archive obstat files, where
                node        = position in suite definition tree
                streamClass = class for current stream
        """

        # Only archive monitor-only observation types in stream "lwda"
        if ip.LMONITORING and streamClass.stream != "lw":
             obs_list = self.obs_reduced_list
        else:
             obs_list = self.obsgrp_list

        for obsgrp in obs_list:
            if obsgrp not in ["amsua_allsky"]:
                tsk = node.task("obstat_archive_" + obsgrp)
                if obsgrp in ["amsua", "ssmis", "hirs", "satob", "geos",
                              "airs", "iasi", "gpsro", "cris"]:
                    tsk.add(Variables({"MEM": ip.MEM_BIG_SERIAL}))
                elif obsgrp == "smos":
                    node.task("obstat_archive_smosland").add(
                        Variables(MEM= 4000))

    def obstat_run(self, node, streamClass):
        """ Run obstat for different observation types, where
                node        = position in suite definition tree
                streamClass = class for current stream
        """

        tuner = { "atms": {"NPES":    8},
                  "smos": {"NPES":    8},
                  "smosland": {"NPES":    8, "THREADS": 4},
                  "iras": {"NPES":    4},
                  "gpsro": {"THREADS":    2},
                  "hirs": {"NPES":    8, "THREADS": 2},
                  "amsua": {"NPES":    8, "THREADS": 2},
                  "airs": {"NPES":    8, "THREADS": 4},
                  "iasi": {"CPUTIME": 5000, "NPES":    8, "THREADS": 4},
                  "cris": {"CPUTIME": 5000, "NPES":    8, "THREADS": 4},
                  "geos": {"NPES":    2, "THREADS": 2},
                  "satob": {"NPES":    2, "THREADS": 2},
                  }
        for obsgrp in ["ssmi", "ssmis", "amsre", "tmi", "mwri", "scatt", "meris", "nexrad"]:
            tuner[obsgrp] = {"NPES":    2}

        # Only calculate obs departure stats for monitor-only 
        # observation types in stream "lwda"
        if ip.LMONITORING and streamClass.stream != "lw":
             obs_list = self.obs_reduced_list
        else:
             obs_list = self.obsgrp_list

        for obsgrp in obs_list:
            if obsgrp not in ["amsua_allsky"]:
                tsk = node.task("obstat_" + obsgrp)

            try:
                tsk.add(Variables(tuner[obsgrp]))
            except:
                pass

            if obsgrp == "smos":
                node.task("obstat_smosland").add(
                    Variables(tuner["smosland"]))

    def obtime_run(self, node, obtime_trigger, streamClass):
        """ Run obtime observation time-series processing, where
                node           = position in suite definition tree
                obtime_trigger = trigger for obtime family
                streamClass    = class for current stream
        """

        with node.family("obtime") as fobtime:
            fobtime.add(Trigger(obtime_trigger),
                        Variables({"WSHOST": ip.WEBHOST}),
                        Task("get_obtime").add(
                            Variables(MONITOR_ONLY= ip.MONITOR_ONLY)))

            with fobtime.family("plot") as fplot:
                fplot.trigger("get_obtime == complete")

                # Only plot observation time series for monitor-only 
                # observation types in stream "lwda"
                if ip.LMONITORING and streamClass.stream != "lw":
                     obs_list = self.obs_reduced_list
                else:
                     obs_list = self.obsgrp_list

                for obsgrp in obs_list:
                    if obsgrp not in ["amsua_allsky", "ralt", "amsr2"]:
                        if obsgrp in ["conv"]:
                            fplot.task("obtime_upperair")
                            fplot.task("obtime_surf")
                        else:
                            fplot.task("obtime_" + obsgrp)

                fplot.task("obtime_varbc")
                if not ip.MONITOR_ONLY:
                    fplot.task("obtime_cond_number")
                if ip.LMON_ERA:
                    fplot.task("obtime_usage")
            return fobtime

    def satimsim(self, node, fam, streamClass):
        """ Satellite image simulation, where:
              node        = position in suite definition tree
              fam         = name of stream/time family
              streamClass = class for current stream
        """

        fchours = streamClass.fchours
        if streamClass.longfclength[fam] > fchours:
            fcfam="fclong"
        else:
            fcfam="fc"
        mainPath = "../../../main/%s" % fam
        fcPath = mainPath + "/%s/model" % fcfam
        lagPath = "../../../lag/%s" % fam

        with node.family("satim") as fsatim:
            fsatim.add(Variables({"MEM": ip.MEM_LARGE_SERIAL}))

            satimloop = ip.SATIMSTART
            while satimloop <= ip.SATIMEND:
                satimfam = "satim_%d" % satimloop
                with fsatim.family(satimfam) as fsat:
                    fctrigger = "((" + fcPath + " == complete or " \
                              + fcPath + ":step ge %d)" % satimloop \
                              + " and %s:YMD == %s:YMD)" \
                                                % (mainPath, lagPath) \
                              + " or %s:YMD > %s:YMD" \
                                                % (mainPath, lagPath)
                    fsat.add(
                        Trigger(fctrigger),
                        Variables({"IMAGETIME": satimloop,
                                   "WMOID":     "undef"}))
                    with fsat.family("retr") as fretr:
                        fretr.task("satimsim").add(
                            Variables({"SATIM_MODE": 1}))

                    with fsat.family("sat") as fsats:
                        fsats.add(Trigger("retr == complete"),
                                  Variables({"SATIM_MODE": 2}))

                        for satid in geosIds:
                            satidfam = "sat_%d" % satid
                            with fsats.family(satidfam) as fsati:
                                fsati.task("satimsim").add(
                                    Variables({"WMOID": satid}))

                    with fsat.family("satim_flush") as fsatf:
                        fsatf.add(
                        Trigger("sat == complete"),
                        Variables({"SATIM_MODE": 3}))
                        fsatf.task("satimsim")

                satimloop += ip.SATIMSTEP

        node.task("archive_satim").add(
            Trigger("satim == complete"),
            ic.resources.priority("store"))

        return fsatim

    def call_feedback(self, node):
        if 1: raise BaseException
        return node
##########################
## APPEND from OD

obsfiles_list = [ 
    "nonbin", "ers1_wa", "eas1", "ers1_wi", "ers1_ra", "rtovs", "ssbt",
    "sst", "atov", "grad", "goga", "stor", "trmm", "sbuv", "airs", "ice", 
    "s4kn", "ateu", "amsa", "mhsa", "hirs", "amsr", "rado", "iasi",
    "gras", "modw", "avhn", "atap", "atms", "g2to", "grst", "emer", "j2nb", 
    "j2eo", "asel", "smiu", "sb19", "mtsa", "fy3a", "cori", "cris",
    "osca", "emip",
    "usrr", "smos",
    ]

obsfiles = { "nonbin": [ "BUFR", "bufr", "bufr"],             
             "ers1_wa": [ "UWAX", "wavescat", "wavescat"],
             "eas1": [ "EAS1", "wavesar", "wavesar"],
             # "ers1_wi": [ "UWIX", "scatt", "scatt"],
             "ers1_wi": [ "UWIX", "scat", "scatt"],
             "ers1_ra": [ "URAX", "ralt", "ralt"],
             "rtovs": [ "TOVH", "tovh", "tovh"],
             "ssbt": [ "SSBT", "ssbt", "ssbt"],
             "atov": [ "ATOV", "atov", "atov"],
             "amsa": [ "AMSA", "amsa", "amsa", "pp2" ],
             "mhsa": [ "MHSA", "mhsa", "mhsa", "pp2" ],
             "hirs": [ "HIRS", "hirs", "hirs", "pp2" ],
             "amsr": [ "AMSR", "amsre_aq", "amsr" ],
             "rado": [ "RADO", "gpsro", "rado" ],
             "gras": [ "GRAS", "gras", "gras", "pp2" ],
             "grad": [ "GRAD", "grad" ],
             "goga": [ "GOGA", "grad2", "pp2" ],
             "sst" : [ "nil", "nil", "pp1" ],
             "ice" : [ "nil", "nil", "pp1" ],
             "bice": [ "nil", "nil", "pp1" ],
             "stor": [ "STOR", "storm" ],
             "trmm": [ "TRMM", "tmi", "trmm" ],
             "sbuv": [ "SBUV", "reo3", "reo3" ],
             "sb19": [ "SB19", "reo3_noaa19", "reo3_noaa19" ],
             "ateu": [ "ATEU", "amsu_ears", "amsu_ears"],
             "atms": [ "ATMS", "atms", "atms", "pp2"],
             "airs": [ "AIRS", "airs", "airs" ],
             "smiu": [ "SMIU", "ssmisbt", "smiu" ],
             "iasi": [ "IASI", "iasi", "iasi", "pp2" ],
             "fy3a": [ "FY3A", "vass", "fy3a", "pp2" ],
             "cori": [ "CORI", "windsatbt", "cori", "pp2" ],
             "crit": [ "CRIT", "cris", "cris", "pp2"],
             "smos": [ "SMOS", "smos", "smos", "pp4" ],
             "emip": [ "EMIP", "mipas_12", "mipas_12", "pp2" ],
             "s4kn": [ "S4KN", "imssnow", "inssnow" ],

             "g2to": [ "G2TO", "reo3_gome2", "g2to", "pp2" ], # add to reo3
             "modw": [ "MODW", "dbmodiswinds", "modw", "pp2"], # add to bufr
             "avhn": [ "AVHN", "avhrrwinds", "avhn", "pp2" ], # add to bufr
             "mtsa": [ "MTSA", "mtsa_data", "mtsa_data", "pp2" ], # add to bufr
             "atap": [ "ATAP", "amsu_pacrars", "atap" ], # add to atovsairs
             "grst": [ "GRST", "ostia", "grst" ],

             "emer": [ "EMER", "envisat_meris", "emer" ],
             "j2nb": [ "J2NB", "j2nb", "j2nb", "pp2" ],
             "j2eo": [ "J2EO", "j2eo", "j2eo", "pp2" ],
             "asel": [ "ASEL", "ascat", "asel", "pp2" ],

             "osca": [ "OSCA", "oscat", "osca", "pp2" ],

             "amet": [ "BUF1", "AMET.temp", "amet", ],
             "pgps": [ "PGPS", "PGPS.temp", "pgps", ],
             "usrr": [ "USRR", "nexrad_rr", "usrr" ],

             # MACC
             "bss2": [ "BSS2", "bss2", "bss2", "pp3" ],
             "g2nd": [ "G2ND", "g2nd", "g2nd", "pp3" ],
             "gsd2": [ "GSD2", "gsd2", "gsd2", "pp3" ],
             "ikco": [ "IKCO", "ikco", "ikco", "pp3" ],
             "kond": [ "KOND", "kond", "kond", "pp3" ],
             "maer": [ "MAER", "maer", "maer", "pp3" ],
             "mpc5": [ "MPC5", "mpc5", "mpc5", "pp3" ], # ???
             # "mpco": [ "MPCO", "mpco", "mpco", "pp3" ],
             "nos7": [ "NOS7", "nos7", "nos7", "pp3" ],
             # "sbu8": [ "SBU8", "sbu8", "sbu8", "pp3" ],

             }
#####################################################################
def set_getobs(obsh, hpch):
    """ create the scring OBSFILE_LIST_HPCF """
    return Variables(OBSFILE_OBSHOST= obsh,
                     OBSFILE_HPCF=    hpch)
#####################################################################
def onpp(node, hpp, obsfile,xpp="pp2"):
    """ OBSHOST + OBS_BASE """
    node.add(Variables(OBSHOST= xpp,
                       OBS_BASE= "/" + xpp))
    return "/" + xpp + "/main/extractions%s/%s" % (hpp, obsfile)

class ObservationsGet(Observations):
    def __init__(self, defs=None):
        super(ObservationsGet, self).__init__()
        self.obs_setlists()
        self.obsfamilies = ['get', 'getm30']
        self.prefix = 'da'
        self.externs = []
        self.defs = defs

    def obs_fetch(self, node, fam, streamClass, trig=None):
        node.task("fetchmars").add(Trigger(self.obsfamilies))
        postfix = ""

        streamClass.obs_fetch_fields(node, fam, trig)

        self.obs_trigger = ''
        happ_ref = "/pp1/main/extractions/"

        fobs = node
        for obsfam in self.obsfamilies:
            with fobs.family(obsfam) as fobsfam:
                if "m30" in obsfam:
                    postfix = "minus30"
                    fobsfam.add(Variables(MINUS30= 1))
                else:
                    fobsfam.trigger(obsfam + "m30 eq complete")

                basexx = ic.only_num(fobs.fullname()) # ???? BEWARE
                if obsfam in ("getplus6", "getplus6m30"):
                    var, familym6 = ic.plus6(basexx, False)
                    fobsfam.add(var)
                    hp = "%s%s%s%s" % (happ_ref, self.prefix, familym6, postfix)
                    hpp = "/%s%s%s" % (self.prefix, familym6, postfix)
                    self.obs_trigger += ' and ./%s==complete' % obsfam

                elif obsfam == "getminus6":
                    minus6(fobsfam)
                    hp = "%s%s%s%s" % (happ_ref, self.prefix, familym6, postfix)
                    hpp = "/%s%s%s" % (self.prefix, familym6, postfix)
                    self.obs_trigger += ' and ./%s==complete' % obsfam

                elif obsfam in ("get", "getm30"):
                    hp  = happ_ref + self.prefix + basexx + postfix
                    hpp = "/" + self.prefix + basexx + postfix
                    familym6 = basexx + postfix
                    self.obs_trigger = './%s==complete' % obsfam

                else:
                    raise BaseException

                fobsfam.inlimit(ic.psel() + "/limits:obs_get")
                fobsfam.inlimit("/limits:obs_get")
                trg = "" # []
                for obsfile in obsfiles_list:
                    if obsfile=="cris": obsfile="crit" # ???
                    tsk = fobsfam.task("get_%s" % obsfile).add(
                        If(test= obsfile == "iasi",
                           then= Late("-s 00:02 -c +00:07"),
                           otow= Late("-s 00:02 -c +00:04")))

                    hptask = hp + "/" + obsfile

                    if obsfile == "sst":
                        tsk.add(Variables(OBSFILE_OBSHOST= "nil",
                                          OBSFILE_HPCF= "nil"))
                        hptask = hptask + "/sst_fdb_%s" % ip.SCHOST

                    elif obsfile == "ice":
                        tsk.add(Variables(OBSFILE_OBSHOST= "nil",
                                          OBSFILE_HPCF= "nil"))
                        hptask = hptask + "/ice_fdb_%s" % ip.SCHOST

                    elif obsfile == "bice":
                        tsk.add(Variables(OBSFILE_OBSHOST= "BICE",
                                          OBSFILE_HPCF= "baltic_ci"),
                                ic.DefcompleteIf(obsfam in ("get", "getplus6")))
                    # print obsfile, obsfiles[obsfile]
                    try:
                        if obsfiles[obsfile] == None: 
                            continue
                        if obsfile not in obsfiles: 
                            continue
                        if obsfiles[obsfile][-1] == "pp2":
                            hptask = onpp2(tsk, hpp, obsfile)

                        tsk.add(set_getobs(obsfiles[obsfile][0],
                                           obsfiles[obsfile][1]),
                                ic.DefcompleteIf(ip.OD_MODE and obsfile == "amsr"),
                                If(test= obsfile == "usrr",
                                   then= Variables(GET_LONG_ORIGIN= 1)))
                    except RuntimeError, err:
                        print "PRB", obsfile, str(err)
                        raise BaseException

                    self.defs.add_extern(hptask)
                    self.externs.append(hptask)

                    trg = "%s eq complete" % hptask
                    # if not USE_PP:
                    #     self.defs.add_extern(hptask + ":1")
                    #     trg += " or %s:1" % hptask
                    if (fobsfam.name() in ("getm30", "getplus6m30")
                        and obsfile == "usrr"): 
                        tsk.add(ic.Defcomplete())
                    else:
                        tsk.trigger(trg)

                if not "m30" in obsfam:
                    fobsfam.add(
                        Task("atovairs").add(
                            Trigger(["get_atov", "get_airs", "get_ateu", 
                                     "get_amsa", "get_mhsa", "get_hirs", 
                                     "get_atap"])),
                        Task("snowlinks").add(
                            Trigger(["get_nonbin", "get_ers1_wi", 
                                     "get_rtovs", "get_s4kn"])),
                        Task("ro_combine").add(
                            Trigger(["get_rado", "get_gras"])),
                        Task("reo3_combine").add(
                            Trigger(["get_sbuv", "get_g2to", 
                                     "get_sb19", "get_emip"])),
                        Task("grad_combine").add(
                            Trigger(["get_grad", "get_goga"])),
                        Task("bufr_combine").add(
                            Trigger(["get_nonbin", "get_modw", 
                                     "get_avhn", "get_mtsa"])),
                        Task("jason2_combine").add(
                            Trigger(["get_ers1_ra", "get_j2nb", "get_j2eo"])))
        trigs = self.obsfamilies
        trigs.append("fetchmars")
        return trigs

    def call_feedback(self, node):
        ffeed = node.family("feedback").add(
            # reduce differences with compare operational
            # ic.joblim(8, ???, 2500),
            Variables(CPUTIME= 2500,
                      PRIORITY= 51,
                      NPES= 8,
                      FBNEW2OLD= 1,                      ))
        ffeed.add(ic.resources.account(node)) # need node already created
        return ffeed

    def gather_endaodb(self, node, trigger_list=None):
        """ Combine ensemble data assimilation ODBs for different obs types
                node         = position in suite definition tree
                trigger_list = list of triggers
        """

        if not "eda" in node.fullname() and not "enda" in node.fullname():
            return

        if not "control" in node.fullname():
            return         

        with node.family("gather_endaodb") as fgather:
            fgather.add(Trigger(trigger_list))
            fgather.task("gather_endaodb_surf_conv") # ???
            for obsgrp in self.obsgrp_list:
                fgather.task("gather_endaodb_" + obsgrp)

class ObservationsGetPlus6(ObservationsGet):
    def __init__(self,defs=None):
        super(ObservationsGetPlus6, self).__init__(defs)
        self.obsfamilies = ['get', 'getm30', 
                            "getplus6", "getplus6m30"]

class LazyDict(dict): 
    # from stackoverflow.com # useful for observations!?
    def keylist(self, keys, value):
        for key in keys:
            self[key] = value 
