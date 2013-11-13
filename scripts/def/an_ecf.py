#!/usr/bin/env python
""" Define data assimilation suite """

from datetime import timedelta
import parameters as ip
import ecf as ecflow 
import inc_common as ic
import inc_obs as io
import inc_stream as ist
import os
from inc_common import Variables, Complete, Trigger, InLimit, Defcomplete, \
     Task, Family, Event, Meter, Label, Late, If, MemoTrigger, FdbTrigger, \
     DefcompleteIf
from inc_common import pmain, plag, fam_from_node, add_ymds, logfiles
from inc_fam import BaseFam, MakeIDATA, FamAnalysis, FamForecast, \
     FamLongForecast, FamFeedBack, FamWSJobs, logTask, MakeOD


#======================================================================
#    Define analysis suite
#======================================================================

class AnalysisSuite(ic.Seed):
    """ Define analysis suite """

    def __init__(self, defs=None, obs=io.Observations(), lim=None):
        """ constructor method, where:
                defs = ecflow suite definiton structure
                obs  = observations
                lim  = absolute path for limits
        """

        self.stype = "an"
        super(AnalysisSuite, self).__init__(defs=defs, stype=self.stype)
        if lim is None:
            plim = "/" + ip.OWNER + "/" + ip.EXPVER + ":"
        else:
            plim = lim + ":"

        self.main_trig = []
        self.maker = MakeIDATA()

        # Set up lists of observation and satellite types
        self.observations = obs

        # Define stream control structures for data assimilation suite
        self.streamControl = ist.StreamControl()

        # Define components of a data assimilation suite
        self.an = FamAnalysis(self.observations, plim)
        self.fc = FamForecast(plim)
        self.longfc = FamLongForecast(plim)
        self.fb = FamFeedBack(self.observations, plim)
        self.ws = FamWSJobs(self.observations, plim)

    #==================================================================
    #    Suite section
    #==================================================================

    def suite(self):
        """ create suite """
        with self.defs.suite(ip.OWNER) as node:
            with node.family(ip.EXPVER) as fexpver:
                self.limits(fexpver)
                self.setup(fexpver)
                with fexpver.family(self.stype) as fan:
                    self.make(fan)
                    self.obs(fan)
                    self.main(fan)
                    self.lag(fan)            
                    self.wsjobs(fan)            
                    self._endFamily(fan)
                self._finalize(fexpver, trig= self.stype + " == complete")
        return node

    #==================================================================
    #    limits section
    #==================================================================

    def limits(self, node):
        """ define limits, where:
                node = position in suite definition tree
        """
        
        self.limits_ = node.fullname() + ":"
        limLow = 3
        limHigh = 5
        if ip.OD_MODE: limLow = 20; limHigh = 20
        lims = {"ARCHIVE_ODB":     limLow,
                "AN":              limLow,
                "FC":              limLow,
                "FCLONG":          limLow,
                "ENDA_PP":         limHigh,
                "FETCH_JB_FIELDS": limHigh,
                "OBSTAT":          limHigh,
                "PREPARE_OBS":     limHigh,
                "SATIM":           limHigh,
                "WSJOBS":          limLow,
                }
        for key, value in lims.items():
            node.add_limit(key, value)

    #==================================================================
    #    setup section
    #==================================================================

    def setup(self, node):
        """ Define suite-level variables and resources, where:
                node = position in suite definition tree
        """

        # Add basic run variables to tree
        self._set_expvars(node)

        # Define super-computer resources
        node.add(ic.resources.onsc())

    def _set_expvars(self, node):
        """ Define suite-level variables, where:
                node = position in suite definition tree
        """

        home = os.getenv("ECF_HOME", "/tmp/%s" % ip.USER)
        ecf_files = home + "/" + ip.OWNER + "/" + ip.EXPVER
        ecf_include = ecf_files + "/include"

        node.add(Variables({
            "ECF_HOME":    home,
            "ECF_FILES":   ecf_files,
            "ECF_INCLUDE": ecf_include,
            "ECF_OUT":     home,
            "ECF_TRIES":   1,
            "EXPVER":      ip.EXPVER,
            "USER":        ip.USER,
            "OWNER":       ip.OWNER,
            "ACCOUNT":     ip.ACCOUNT,
            "SCHOST":      ip.SCHOST,
            "WSHOST":      ip.WSHOST,
            "FLEX_SUBMIT": ip.FLEX_SUBMIT,
            "FSFAMILY":    "an",
            "DELTA_DAY":   0,
            }))

    #==================================================================
    #    make family
    #==================================================================

    def make(self, node, startup=True):
        """ suite start-up code, where
              node    = position in suite definition tree
              startup = True  for call at experiment startup time
                      = False for call at start of new day if
                        ip.REPEAT_SCOPE="day"
        """

        with node.family("make") as fmake:
            self.maker.content(fmake)
            self.maker.add_ymd_hour(fmake)
            self.main_trig += self.maker.main_trigs()
            return fmake

    #==================================================================
    #    looper - function for looping over dates/times/streams
    #==================================================================

    def looper(self, node, name, call_name):
        """ Control looping over dates, times and streams, where
              node = position in suite definition tree
              name = top-level family name, eg "obs", "main", etc
              call_name = name of function which is called for each
                          stream/time/date
        """
        with node.family(name) as x:

            # Loop over streams
            for streamClass in self.streamControl.streamClassList:

                # Loop over hours
                for fam in streamClass.famlist:

                    if name == "crit" and fam in ("06", "18"):
                        continue # ??? hack

                    hour = ic.only_num(fam)
                    start = streamClass.startYMD[fam]
                    end = streamClass.endYMD[fam]
                    with x.family(fam) as xfam:
                        # Set date repeat
                        if not ip.OD_MODE:
                            xfam.repeat("YMD", start, end)
                        elif fam in ("06", "18") and name == "main":
                            xfam.add(Defcomplete())
                        xfam.add(Variables({"HOUR":      hour,
                                            "HOURCYCLE": hour}),
                        streamClass.set_streamvars(fam))
                        call_name(xfam, fam, streamClass)
            return x

    #==================================================================
    #    obs family
    #==================================================================
        
    def obs(self, node):
        """ Observation pre-processing stage, where:
              node = position in suite definition tree
        """

        # Loop over streams/times/dates
        fam = self.looper(node, "obs", self.obs_fam)
        trigs = ["make/setup"]
        if ip.REPEAT_SCOPE == "day":
            trigs.append("make/bins")
            if ip.WAVE:
                trigs.append("make/wconst")
        fam.add(Trigger(trigs))
        return fam

    def _test_first_cycle(self, node):
        """ Test if this is the first cycle, where:
              node = position in suite definition tree
        """
        return node.add(
            Task("test_date").add(Event("first_cycle")))

    def obs_fam(self, fobfam, fam, streamClass):
        """ Observation processing for a given stream, time and date, where
              fobfam      = node for observation stream/time family
              fam         = name of stream/time family
              streamClass = class for current stream
        """    

        # Test if this is the first cycle
        self._test_first_cycle(fobfam)

        # Long-window 4D-var setup
        fobfam.add(streamClass.sub_fs_fam(0, 1))

        # Fetch observations
        log_trig = self.observations.obs_fetch(fobfam, fam, streamClass, 
                                               self.maker.path_bins)
                
        # Pre-process observations
        ffam = self.observations.obs_prepare(fobfam, self.maker.path_bins)
        ffam.inlimit(self.limits_ + "PREPARE_OBS")
        log_trig.append("prepare_obs")

        # Logfiles and top-level obs_fam trigger

        # Don't let obs family get more than ANALYSIS_LAG days ahead
        # of main family
        if not ip.OD_MODE:
            top_trig = "./%s:YMD le (../main/%s:YMD + %s)" % \
                       (fam, fam, ip.ANALYSIS_LAG)
            fobfam.add(logTask(trigs=log_trig,
                               top_trigs=top_trig))
            
    #==================================================================
    #    main family
    #==================================================================

    def main(self, node):
        """ Analysis and forecast steps, where:
              node = position in suite definition tree
        """

        # Loop over streams/times/dates
        fam = self.looper(node, "main", self.main_fam)
        return fam.add(Trigger(self.main_trig))

    def _main_fam_ref(self, node, fam, streamClass):
        """ Artificial family for holding triggers, to simplify
            code-sharing between the structures needed for date-repeat
            by day and date-repeat by stream, where
              node        = node for "main" stream/time family
              fam         = name of stream/time family
              streamClass = class for current stream
        """

        # Do not run tasks with ECF_DUMMY_TASK defined
        ref = node.family("ref").add(
            Variables({"ECF_DUMMY_TASK": ""}))
        top = ref.task("top")
        obs = ref.task("obs")

        if ip.OD_MODE:
            obs.add(Complete(["../obs"]))
            top.add(Complete(["../../make"]))
        elif ip.REPEAT_SCOPE == "stream":
            # Don't let main family get more than ARCHIVE_LAG days
            # ahead of lag family
            top.complete("../../%s:YMD le (../../../lag/%s:YMD + %s)" %
                         (fam, fam, ip.ARCHIVE_LAG))

            # The main family cannot run until its observations are ready
            obs.complete(
                "(../../../obs/%s:YMD gt ../../%s:YMD) or " % (fam, fam) \
                    + "../../../obs/%s == complete" % fam)

        # Add triggers for first guess and first guess errors to
        # experiment's memo dictionary
        trg = streamClass.run_ref(ref, fam)
        BaseFam.memo.update(trg)

    #======================================================================

    def main_fam(self, node, fam, streamClass):
        """ Analysis and forecast for a given stream, time and date, where
              node        = node for stream/time family
              fam         = name of stream/time family
              streamClass = class for current stream
        """    

        # Set up artificial family for holding triggers, to simplify
        # code-sharing between the structures needed for date-repeat
        # by day and date-repeat by stream
        self._main_fam_ref(node, fam, streamClass)

        # Long-window 4D-Var
        nsplit4dwin = streamClass.nsplit4dwin

        # Analysis
        with node.family("an") as fan:
            self.an.content(fan, fam, streamClass)

        # Forecast to cycle the data assimilation forward in time, starting
        # from the last synoptic hour in the 4D-Var window
        with node.family("fc") as ffc:
            self.fc.content(ffc, fam, streamClass)

        log_trig = ["an", "fc"]

        # A separate long forecast step is needed if a long forecast is
        # requested at the analysis family time, but this is not the last
        # synoptic hour in the 4D-Var window
        if streamClass.longfclength[fam] > 0:
            with node.family("fclong") as flongfc:
                self.longfc.content(flongfc, fam, streamClass)
            log_trig.append("fclong")

        # Calculate Ensemble Data Assimilation statistics
        fpp = streamClass.calc_eda_statistics(node, log_trig, 
                              self.limits_ + "ENDA_PP")
        if fpp is not None:
            log_trig.append(fpp)

        # Calculate JB statistics
        fjb = streamClass.calc_jb_statistics(node,
                              self.limits_ + "FETCH_JB_FIELDS")
        if fjb is not None:
            log_trig.append(fjb)

        # Add logfiles task
        if not ip.OD_MODE:
            node.add(logTask(log_trig))
        return node

    #==================================================================
    #    lag family
    #==================================================================

    def lag(self, node):
        """ Archiving and diagnostics, where:
              node = position in suite definition tree
        """

        # Loop over streams/times/dates
        return self.looper(node, "lag", self.lag_fam)

    def lag_fam(self, node, fam, streamClass):
        """ lag family processing for a given stream, time and date, where
              node        = node for "lag" stream/time family
              fam         = name of stream/time family
              streamClass = class for current stream
        """

        fchours = streamClass.fchours
        nsplit4dwin = streamClass.nsplit4dwin
        clean_trig = ["fb"]

        node.add(Variables(FCLENGTH=     streamClass.fclength[fam],
                           NSPLIT4DWIN=  nsplit4dwin))

        # Archive data to MARS
        farch = self.lag_fam_arch(node, fam, streamClass)
        if farch is not None:
            clean_trig.append("archive")

        # Save files to ECFS, obstat plotting
        with node.family("fb") as ffb:
            ffb.add(DefcompleteIf(fam in ("06","18"))) # OD_MODE
            self.fb.content(ffb, fam, streamClass)

        # Satellite image simulation
        if ip.LSATIMSIM:
            if streamClass.fclength[fam] > fchours or \
               streamClass.longfclength[fam] > fchours:
                fsatim = self.observations.satimsim(node, fam, streamClass)
                fsatim.inlimit(self.limits_ + "SATIM")
                clean_trig.append("archive_satim")

        if ip.OD_MODE: 
            return node

        # Clean up disk space at end of cycle
        node.task("clean_cycle").add(Trigger(clean_trig))

        # Is this the last cycle in the day?
        last_fam = streamClass.famlist[-1][-2:]
        node.task("rmfdb").add(
                Trigger("clean_cycle==complete"),
                Variables({"LAST_FAM": last_fam}))

        # Add logfiles task
        node.task("logfiles").add(
                Trigger("rmfdb==complete"))

        return node

    def lag_fam_arch(self, node, fam, streamClass):
        """ archiving to MARS for a given stream, time and date, where
              node        = node for "lag" stream/time family
              fam         = name of stream/time family
              streamClass = class for current stream
        """

        if not ip.DO_ARCHIVE:
            return None

        mainPath, lagPath, add_ymd = add_ymds(node, fam)

        is_long = (streamClass.fclength[fam] > streamClass.fchours) \
            or (streamClass.longfclength[fam] > 0)
        endanens = streamClass.endanens
        fc_trig = "%s/fc==complete %s" % (mainPath, add_ymd)

        with node.family("archive") as farch:
            farch.add(ic.resources.priority("store"),
                      Variables({"FSFAMILY": "mars"}))

            # Archive EDA errors
            streamClass.err_save(farch, 
                "(%s/enda_pp == complete" % mainPath \
                + " and %s/jb_stats == complete)" % mainPath \
                + " or (%s:YMD gt %s:YMD)" % (mainPath, lagPath))

            # Archive fields
            with farch.family("archive_fields") as farchfd:
                farchfd.trigger(fc_trig)
                arch_trig = self.an.archiver(farchfd)

                # Archiving for long forecast
                if is_long:
                    with farchfd.family("longfc") as flongfc:
                        flongfc.add(Variables({"ARCHTYPE": "fc"}))

                        # Is there a separate long forecast family?
                        if streamClass.longfclength[fam] > 0:
                            longfc_trig = "%s/fclong==complete %s"\
                                          % (mainPath, add_ymd)
                            flongfc.trigger(longfc_trig)
                            self.longfc.archiver(flongfc)
                        else:
                            self.fc.archiver(flongfc)
                        arch_trig.append("longfc")

                    farchfd.task("clean").add(Trigger(arch_trig))

            # Archive ODBs
            fix = ""
            if streamClass.endanensodb > 0:
                fix = "/control"
            archodb_trig = ["../fb%s/archive_prepare" % fix]

            self.observations.archive_odb(farch, streamClass).add(
                InLimit(self.limits_ + "ARCHIVE_ODB"),
                Trigger(archodb_trig))

        return farch

    #==================================================================
    #    wsjobs family
    #==================================================================

    def wsjobs(self, node):
        """ Workstation jobs, where:
                node = position in suite definition tree
        """

        return self.looper(node, "wsjobs", self.ws.content)

    #==================================================================
    #    endFamily - final part of an family
    #==================================================================

    def _endFamily(self, node):
        """ Final part of an family, where:
                node = position in suite definition tree
        """

        # Flush MARS data from cache
        flush_trigger = ["make", "obs", "main", "lag", "wsjobs"]

        finaltime = ip.FINALTIME
        ymd = finaltime / 100
        hour = "%02d" % (finaltime % 100)

        node.task("flush").add(
            Trigger(flush_trigger),
            Variables({"YMD":  ymd,
                       "HOUR": hour}))

    #==================================================================
    #    finalize - Clean up and remove experiment
    #==================================================================

    def _finalize(self, node, trig="an == complete"):
        """ Clean up and remove experiment, where:
                node = position in suite definition tree
                trig = trigger
        """

        finaltime = ip.FINALTIME
        ymd = finaltime / 100
        hour = "%02d" % (finaltime % 100)

        # Delete fields data base
        node.task("wipefdb").add(
            Trigger(trig),
            Variables({"YMD":      ymd,
                       "HOUR":     hour,
                       "FSFAMILY": "cancel"}))
                    
        # Cancel experiment
        node.task("cancel").add(
            Trigger("wipefdb == complete"),
            ic.resources.onws(),
            Variables({"YMD":      ymd,
                       "HOUR":     hour,
                       "FSFAMILY": "cancel"}))
   
#======================================================================
#    End of definition of class AnalysisSuite
#======================================================================

class AnalysisSuiteOD(AnalysisSuite): # AnOriginal): 
    """ OD structure differs slightly ...
    original top an/fc structure makes is simpler for res/lag triggers
    """

    def __init__(self, defs=ecflow.Defs()):
        if ip.CATCHUP_MODE:
            obs = io.Observations()
        else: # elsif streamClass.stream in ("scda", "bc"):
            obs = io.ObservationsGet(defs)

        lim = "/" + ip.SELECTION + "/limits"
        super(AnalysisSuiteOD, self).__init__(defs, obs, lim)

        self.maker = MakeOD()
        self.ymd_clause = \
            pmain() + ':YMD gt %s:YMD) or (' % plag() + \
            pmain() + ":YMD eq %s:YMD" % plag()
        self.ws = None

    def _finalize(self, node, trig="an == complete"):
        """ 'Til Ragnarok """
        pass

    def _endFamily(self, node):
        pass

    def _set_expvars(self, node):
        node.add(Variables({
            "ECF_HOME":    ic.resources.home(add="output"),
            "ECF_FILES":   ic.resources.home(),
            "ECF_INCLUDE": ic.resources.home(add="include"),
            "ECF_OUT":     ic.resources.home(add="remote"),
            "ECF_URL_CMD": ip.URLCMD,
            "ECF_TRIES":   2,
            "ECF_LOGTIMEOUT": 10,
            "USER":        ip.USER, # ic.resources.user(),
            "ACCOUNT":     ip.ACCOUNT,
            "SCHOST":      ip.SCHOST,
            "DELTA_DAY":   0, }))

    def _repeat(self, node):
        node.repeat(start=ip.INIBEGINDATE, end=ip.INIENDDATE)
        return node

    def main(self, node):
        """ Analysis and forecast """
        ffam = super(AnalysisSuiteOD, self).main(node)
        return self._repeat(ffam)

    def lag(self, node):
        """ Analysis and forecast """
        ffam = super(AnalysisSuiteOD, self).lag(node)
        return self._repeat(ffam)

    def _test_first_cycle(self, node):
        return node.add(Variables(FSFAMILY="an"))

    def _ignore(self, fam, streamClass):
        """ tune stream-families not to appear in the suite"""
        if 1: return streamClass.streamName != "DCDA"

        return (
            ("bc" in fam and ("00" in fam or "12" in fam))
            or fam in ("18dc", "dc18", "06dc", "dc06")
            or (streamClass.streamName == "DCDA" and 
                fam in ("06", "18", "06dc", "dc06", "18dc", "dc18"))
            or (streamClass.streamName == "LWDA")
            or (streamClass.stream == "ed" and fam in ["06","18"])
            )

    def limits(self, node):
        lims = { "c2a": 100,
                 "c2b": 100,
                 "lxab": 100,
                 "localhost": 20,
                 "obs_get": 10,
                 "reservation": 1,
                 "ecfs": 10,
                 "mars": 10,
                 "ml": 3,
                 "obs": 10,

                 ### ??? clean what is not used:
                 "feedback": 10, "incoming": 1, "wrep": 10, "inidata": 2, "obstat": 5,
                 "prod_bc": 8, "prod_bc2": 5, "prodcheck": 5, "prodwave": 2,
                 "sync_data": 1, "sync_fdb": 1,
                 
                 }

        with node.family("limits") as fli:
            fli.add(ic.Defcomplete())
            for key, val in lims.items():
                if key is None: raise BaseException
                fli.add(ic.Limit(key, val))
                self.defs.add_extern("/limits:%s" % key)

            # fli.add(ic.Limit("None", 1)) # temp ??? FIX
            # self.defs.add_extern("/limits:None")

            super(AnalysisSuiteOD, self).limits(fli)
            return fli

    def obs_fam(self, node, fam, streamClass):
        if self._ignore(fam, streamClass):
            return None
        return super(AnalysisSuiteOD, self).obs_fam(node, fam, streamClass)

    def main_fam(self, node, fam, streamClass):
        if self._ignore(fam, streamClass):
            return None

        fobs = node.family("obs").add(
                   If(test= ip.OD_MODE,
                      then= Variables(ECF_FILES=ic.resources.home(add="obs"))))
        self.obs_fam(fobs, fam, streamClass)

        return super(AnalysisSuiteOD, self).main_fam(node, fam, streamClass)

    def lag_fam(self, node, fam, streamClass):
        if ("bc" in fam and ("00" in fam or "12" in fam)
            or (streamClass.streamName == "LWDA")
            or ("lw" in fam)):
            return None
        return super(AnalysisSuiteOD, self).lag_fam(node, fam, streamClass)

    def _geometry(self, kind):
        return None

    def lag_fam_arch(self, node, fam, streamClass):
        self._lag_clean(node, fam, streamClass) # SYNC

        self._lag_sync(node, fam, streamClass) # SYNC

        node = node.family("archive")

        # Archive EDA errors
        streamClass.err_save(node)

        if fam in [ "12bc", "bc12", "00bc", "bc00"]: return
        """ sets up the archive family used in an analysis type suite """
        is_eda = "eda" in node.fullname() or "enda" in node.fullname()
        is_macc = "macc" in node.fullname()

        path = "(%s and " % self.ymd_clause + pmain()
        trgs = { "06": path + "/12/prod/06an==complete)",
                 "18": path + "/00/prod/18an==complete)",
                 "12": # : , "00"] and not is_eda:
                     path + "/%s/prod/006==complete) and " % fam + 
                 path + "/%s/prod/12an==complete)" % fam,
                 "00": path + "/%s/prod/006==complete) and " % fam + 
                 path + "/%s/prod/00an==complete)" % fam,
                 "06bc": path + "/%s/prod/006==complete)" % fam,
                 "18bc": path + "/%s/prod/006==complete)" % fam,
                 "12dc": None, "00dc": None,
                 "enda12": None, "enda00": None,                  
                 "enda06": None, "enda18": None,
                 }

        trg = trgs[fam]
        extra = ""
        # really specific, this is not self.fclength
        if fam in ("00", "12", "enda12", "enda00", "ed00", "ed12"):
            length = 240
        elif "dc" in fam:
            length = 60 # needs to be 60 for fsobs add on
        elif fam in ("06", "18"):
            length = 6
        elif "bc" in fam:
            length = 9

        if fam in ("06"):
            extra = pmain() + "/00dc/an/dcda_to_da eq complete and "
        elif fam in ("18"):
            extra = pmain() + "/12dc/an/dcda_to_da eq complete and "
        node.add(
            Trigger("(%s and " % self.ymd_clause + 
                    pmain() + "/%s/an eq complete and " % fam + extra + 
                    pmain() + "/%s/fc eq complete)" % fam),
            ic.resources.account(node),
            Variables(EMOS_TYPE="an",
                      FSFAMILY="mars",
                      ECF_FILES= ic.resources.home(add="archive")),
            ist.marstask("ansfc"),

            ist.marstask("anml").add(
                InLimit(ic.psel() + "/limits:ml"),
                Variables(MAXTIME= 6000),
                If(test= fam in ("06bc", "18bc", "bc18", "bc06"),
                   then=Variables(EDFAMILY= "true")),
                   
                Trigger("ansfc:fdb or ansfc==complete")),

            ist.marstask("anpl").add(
                Trigger("anml:fdb or anml==complete")),

            ist.marstask("anwave").add(
                Trigger("ansfc:fdb or ansfc==complete"),
                Variables(LFC_DIR_FREQ= "false")),

            ist.marstask("anil").add(
                Trigger("anpl:fdb or anpl==complete")))

        node.add(
                ist.marstask("ice_nmc").add(
                    ic.resources.set_oper(),
                    Trigger("ansfc:fdb or ansfc==complete")),
                ist.marstask("sst").add(
                    ic.resources.set_oper(),
                    Trigger("ansfc:fdb or ansfc==complete"),
                    If(test= fam not in ("00", "12"),
                       then=Variables(FCLENGTH=streamClass.fclength[fam])),
                    If(test= fam in ("06", "18"),
                       then=Variables(FCLENGTH=60)),
                    If(test= fam in ("00dc", "12dc"),
                       then=Variables(FCLENGTH=streamClass.fclength[fam]))))

        with node.family("obs") as fobs:
            if is_eda:
                fobs.add(Variables(SUBFSFAMILY= "/control"))
            fobs.add(DefcompleteIf(fam in ("06", "18")))
            if fam in ("06", "06bc", "bc06"):
                tsk = fobs.task("highres").add(
                    ic.resources.onws(),
                    ic.Defcomplete())

            fobs.add(
                ic.InLimit(ic.psel() + "/limits:obs"),
                Variables(FSFAMILY= "an"),
                Task("ai").add(
                    ic.resources.marslabel(),
                    Variables(TYPE= "ai"),
                    Trigger("(%s and " % self.ymd_clause + pmain() + 
                            "/%s/obs/prepare_obs==complete)" % fam)),
                Task("filter_reo3"))

        if fam in ("12", "12dc"): # ??? shall we keep 12dc
            node.task("flush").add(
                ic.resources.marslabel(),
                Variables(STREAM="oper"))

        if fam in ("00", "12") and not is_eda and not is_macc:
            steps = { 
                  "144": { 0:  "93/TO/144/BY/3",
                           3: "93/TO/144/BY/3",
                           6: "96/TO/144/BY/6" },
                  "240": { 0: "150/TO/240/BY/6",
                           3: "",
                           6: "150/TO/240/BY/6",}}

            for fcstep in steps:
                node.family("fc%s" % fcstep).add(
                    DefcompleteIf(fam in ("06", "18")),
                    If(test= steps[fcstep][3] != "",
                       then= Variables(STEPS=  steps[fcstep][0],
                                 STEPS3= steps[fcstep][3],
                                 STEPS6= steps[fcstep][6]),
                       otow= Variables(STEPS=  steps[fcstep][0],
                                 STEPS6= steps[fcstep][6])),
                    Variables(FCLENGTH= streamClass.fclength[fam]),
                    ist.marsfctask(fcstep, fam),
                    ist.mars_fctrigger(fam, fcstep, None))

        if fam in ("00", "12") and streamClass.stream == "ed":
            import satim
            node.add(satim.Satim().call_satim_arch(fam))

        elif fam in [ "00dc", "12dc"] and not is_macc: # DCDA
            node.add(
                ist.marstask("fc12g").add(
                    Trigger("(%s and " % self.ymd_clause +
                            pmain() + "/%s/fc/model==complete)" % fam),
                    Variables(STEPS= "0/TO/60/BY/3",
                              STEPS_SPECTRAL= "3/TO/60/BY/3"),
                    ic.plus6(fam)))

        farchodb = self.observations.archive_odb(node, streamClass).add(
            Trigger("../fb%s/feedback/archive_prepare eq complete" %  
                    streamClass.get_path()),
            Variables(ECF_FILES= ic.resources.home(add="smsfiles")),
            ic.DefcompleteIf(fam in ("06", "18")))
        streamClass.arch_fc(node, fam, self.ymd_clause)

        trgs = ["ansfc", "anml", "anpl", "anwave", "obs"]
        if fam in ("12", "12dc"):
            tsk = node.task("rmfdb")
            if not is_eda and not is_macc:
                trgs.append("archive_odb")
                tsk.add(Trigger(trgs))                
        elif fam in ("06bc", "bc06"):
            trgs.append("archive_odb")
            node.task("rmfdb").add(
                Trigger(trgs))
        return node

    def _lag_clean(self, node, fam, streamClass):
        is_eda = streamClass.stream == "enda" 
        if fam not in ("06", "18", "06bc", "18bc") and streamClass.stream != "enda":
            node.family("ddh").add(
                Task("ddh").add(
                    Trigger("(%s and " % self.ymd_clause +
                            pmain() + "/%s/fc==complete)" % fam)),
                If(test= fam == "00dc", then= Variables(EMOS_BASE="06")),
                If(test= fam == "12dc", then= Variables(EMOS_BASE="18")),
                Variables(ECF_FILES=ic.resources.home("fc")))

        if streamClass.endaset == "" or streamClass.stream in ("ed", "dc", "scda"):
            addset = "control"
        else:
            joined = ' '.join(streamClass.endaset)
            addset = joined.replace("/", "")

        clean_trg = ["fb"]
        if streamClass.stream=="ed": # and ip.OD_MODE:
            if fam in ("06"): 
                clean_trg = ["archive", "../00dc/clean"]
            elif fam in ("18"): 
                clean_trg = ["archive", "../12dc/clean"]

        
        fclean = node.family("clean").add(
            Variables(ECF_FILES=ic.resources.home("smsfiles")),
            Trigger(clean_trg),
            Task("clean_an").add(
                Variables(FSFAMILY="an",
                          ENDASET=addset))) # ???
                
        if fam in ("00", "12", "06bc", "18bc", "06", "18", "00dc", "12dc"): 
            fclean.task("rmofdb").add( # ??? TODO remove 06 18
                Variables(ECF_FILES=ic.resources.home("archive")))

        fclean.task("clean_fc").add(
            Trigger("clean_an==complete"),
            Variables(FSFAMILY="fc", 
                      ENDASET=addset)) # ???
            # ENDASET=' '.join(streamClass.endaset)))
        if (is_eda or "dc" in fam):
            fclean.task("cleanplus6_an").add(
                Trigger("clean_an==complete"),
                Variables(FSFAMILY= "an",
                          ENDASET= "control",),
                ic.plus6(fam))
            
            fclean.task("cleanplus6_fc").add(
                Trigger("clean_fc==complete"),
                Variables(FSFAMILY="fc",
                          ENDASET= "control"),
                ic.plus6(fam))           
        
    def _lag_sync(self, ffam, fam, streamClass): # DCDA
        """ hpc data synchronisation family """
        if not fam in ("00", "00dc", "12",   "12dc", 
                       "dc12", "dc00", "ed00", "ed12"):
            return 

        with ffam.family("sync") as fsync:
            fsync.add(Trigger("(%s and " % self.ymd_clause +
                              pmain() + "/%s/an==complete)" % fam),
                      ic.resources.set_oper(),
                      Variables(EMOS_TYPE= "an",
                                FSFAMILY=  "an",
                                ECF_FILES= ic.resources.home(add="sync")))

            tsk = fsync.task("sync_bias")
            # not to attempt to copy non existent file:
            is_eda = "eda" in ic.selection() or "enda" in fam
            is_dc_or_eda = "dc" in fam or is_eda
            if not is_dc_or_eda:
                tsk.add(Variables(CALC_PSBIAS= "false"))

            if is_eda:
                trg = pmain() + "/%s/fc==complete" % fam
            else:
                trg = "(%s and (" % self.ymd_clause + \
                    pmain() + "/%s/fc/model:step gt 6 or " % fam + \
                    pmain() + "/%s/fc/model==complete))" % fam
            tsk.trigger(trg)

            def sync(node, name):
                with node.family(name) as fsync:
                    tsk = fsync.task("sync_an").add(ic.resources.marslabel())
                    if is_dc_or_eda:
                        tsk.add(ic.plus6(fam))

                    fsync.task("sync_clean")

                    fsync.task("sync_fc").add(
                        ic.resources.marslabel(),
                        If(test= is_dc_or_eda,
                           then= ic.plus6(fam)))

                    tsk = fsync.task("sync_wv").add(
                        ic.resources.marslabel(),
                        If(test= is_dc_or_eda,
                           then= ic.plus6(fam)))
                    if is_eda:
                        trg = pmain() + "/%s/fc==complete" % fam
                    else:
                        trg = "(%s and (" % self.ymd_clause + pmain() +\
                            "/%s/fc/model:step gt 3 or " % fam + \
                            pmain() + "/%s/fc/model==complete))" % fam
                    tsk.trigger(trg)
                return fsync

            sync(fsync, "bk").add(
                    ic.resources.onsc_bk(),
                    If(test= "dc" in fam,
                       then= Task("dcda_to_da_bk").add(
                        ic.resources.marslabel(),
                        Variables(ECF_FILES= ic.resources.home(add="an")))))

            sync(fsync, "sc")

##################### 

class AnalysisSuiteOD_ENDA(AnalysisSuiteOD):
    """ OD EDA is a standalone suite at the moment """

    def _ignore(self, fam, streamClass):
        return streamClass.stream != "enda"

    def main_fam(self, node, fam, streamClass):
        ffam = super(AnalysisSuiteOD_ENDA, self).main_fam(node, fam, streamClass)
        import inc_mc_eda
        inc_mc_eda.call_eda_mc_init(node=ffam, fam=fam)
       
#======================================================================
#  Evaluate environment variables
#======================================================================

if __name__ == '__main__':

    ECF_HOME = os.getenv("ECF_HOME", "/tmp/%s" % ip.USER)
    ECF_OUT = os.getenv("ECF_OUT", "/tmp/%s" % ip.USER)
    host = os.getenv("ECF_NODE", "localhost")
    port = os.getenv("ECF_PORT", "31415")

#======================================================================
#  Call the analysis
#======================================================================

    DEFS = ecflow.Defs()
    AnalysisSuite(DEFS).suite()

    if ip.OWNER == "map":
        try:
            clt = ecflow.Client(host, port)
            path = "/" + ip.OWNER + "/" + ip.EXPVER
            clt.replace(path, DEFS, True, True)
            print "replacing %s on %s@%s" % (path, host, port)
        except RuntimeError, err:
            print "failed: " + str(err)
            raise BaseException
    else:
        print DEFS

#======================================================================
#    Define client
#======================================================================

        print "Checking Job generation: .ecf -> .job"   
        job_ctrl = ecflow.JobCreationCtrl()                    
        DEFS.check_job_creation(job_ctrl)
        assert len(job_ctrl.get_error_msg()) == 0, job_ctrl.get_error_msg()

    print "Client -> Server: replace experiment definition"
    clt = ecflow.Client(host, port)
    try:
        path = "/" + ip.OWNER + "/" + ip.EXPVER
        print clt.version(), path
        clt.sync_local()
        clt.replace(path, DEFS, True, True)
    except RuntimeError, err:
        print "failed: " + str(err)

