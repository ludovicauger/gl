#!/usr/bin/env python
""" Define analysis and forecast families """

from datetime import timedelta
import parameters as ip
import ecf as ecflow 
import inc_common as ic
import inc_libs as il
import inc_stream as ist
import subprocess
import aeolus
from inc_common import Variables, Trigger, InLimit, Task, \
     Family, Event, Meter, Label, Late, If, MemoTrigger, FdbTrigger
from inc_common import add_ymds, fdb_arch_task

#======================================================================
#    Define base family for analysis, forecast, etc
#======================================================================

class BaseFam(object):
    """ Virtual family from which FamAnalysis, FamForecast,
        FamWsJobs, etc are derived
    """

    """
    A single copy of dictionary memo is shared by instances of
    FamAnalysis, FamForecast, etc. It is used to store information
    about the suite definition tree which can be referenced elsewhere
    in the definition. This is particularly useful when the RD and OD
    suite definitions share low-level code but have a different high-
    level structure. The memo dictionary can store nodes, the absolute
    paths of nodes, lists of triggers, etc. eg:

    BaseFam.memo["restartodb"] = restartodb    # store a node

    BaseFam.memo["feedback"] = ffam.fullname() # store the absolute
                                               # path of a node
    BaseFam.memo["%s/an" % member] = [ready_4dvar, forceinv]
                                               # store a list of triggers
    """

    memo = dict()

    def __init__(self, lims=None):
        """ constructor method, where:
                lims = absolute path for limits
        """
        self.add_to_logs  = []
        self.limits_ = lims
        self.geometry = None

    def content(self, node, fam, streamClass):
        """ family contents, where
                node        = position in suite definition tree
                fam         = name of family for current stream and hour
                streamClass = class for current stream
        """
        return None

    def logs_trigger(self):
        return self.add_to_logs

#======================================================================
#    Define class for analysis
#======================================================================

class FamAnalysis(BaseFam): 
    """ Class for analysis """

    def __init__(self, observations=None, lims=None):
        """ constructor method, where:
                observations = observations
                lims         = absolute path for limits
        """
        super(FamAnalysis, self).__init__(lims)
        self._geometry()
        self.observations = observations
        self.count = 0

    def content(self, node, fam, streamClass):
        """ Define resources for family "an" and call the analysis,
            where:
                node        = position in suite definition tree
                fam         = name of family for current stream and hour
                streamClass = class for current stream
        """
        node.add(
            InLimit(self.limits_ + "AN"),
            If(test= ip.OD_MODE,
               then= (ic.resources.account(node),
                       Variables(FSFAMILY= "an",
                                 PERIOD_4D= streamClass.period_4d,
                                 WINDOW_LENGTH_4D= streamClass.window_length_4d,
                                 WINDOW_OFFSET_4D= streamClass.window_offset_4d,
                                 ECF_FILES= ic.resources.home("an"),
                                 SUBFSFAMILY= "")),
               otow= Variables({"NPES_AN":      ip.NPES_AN,
                                "NPOOLS":       ip.NPES_AN,
                                "REINITIALIZE": streamClass.reinitialize[fam],
                                "NSPLIT4DWIN":  streamClass.nsplit4dwin})), # ??
            Trigger(["ref/obs", "ref/top"]))
        
        streamClass.run_an(node, self.runner,
                           add= If(test= "dc" in streamClass.stream and ip.OD_MODE,
                                   then= Task("dcda_to_da").add(
                    Trigger(["4dvar", "surf_anal"]),
                    Variables(EMOS_TYPE= "an",
                              OPHOST= "%SCHOST%"))))

    def _geometry(self):
        """ Set up OASIS coupling geometry """

        if not ip.LCOUPLO4:
            return

        if  self.geometry is None:
            cmd_an = (ip.BINPATH + "calcgeometry.ksh" +
                    " -i " + str(ip.IFS_THREADS_AN) +
                    " -c " + str(ip.CTM_THREADS_AN) +
                    " -d " + str(ip.DRV_THREADS_AN) +
                    " -I " + str(ip.NPES_AN) +
                    " -C " + str(ip.NPROC_CTM_AN) +
                    " -D " + str(ip.NPROC_DRV) + " -m CTM -p 64")
            self.geometry = Variables(
                TASK_GEOM= subprocess.check_output(cmd_an.split())[:-1])

    def runner(self, node, member, streamClass):
        """ Method to define the content of the analysis, family "an"
            where:
                node        = position in suite definition tree
                member      = ensemble member number
                streamClass = class for current stream
        """
        fan = node
        nsplit4dwin = streamClass.nsplit4dwin

        # Process blacklist
        if member == 0:
            fan.task("black").add(
                If(test= ip.OD_MODE, 
                   then= Variables(ECF_FILES= ic.resources.home("make"),
                                   MEM= 3120)), # ???
                Variables({"MEM":     ip.MEM_BIG_SERIAL,
                           "LFORCE_BL_COMPILE": False}))
            ltrig_list = ["black"]
        else:
            ltrig_list = ["../control/black"]

        # Prepare ODBs
        fodb = fan.family("odb"); 

        fodb.add(streamClass.sub_fs_fam(member, 1))

        if member == 0:
            self.observations.makeodb(fodb, streamClass)

            # restartodb is set complete by default.  It
            # needs to be executed explicitly before 4DVar
            # is rerun
            restartodb = fodb.task("restartodb").add(
                Trigger("makeodb == complete"),
                ic.Defcomplete())
            
            # Store node for later use in a trigger
            BaseFam.memo["restartodb"] = restartodb

            # COPE - continuous observation processing
            if ip.LCOPE:
                self.observations.cope(fodb)
            else:
                pass # JIC
        else:
            restart = BaseFam.memo["restartodb"].fullname()
            fodb.task("copyodb").add(
                Trigger([restart, 
                         restart.replace("restartodb", "makeodb")]))
            
        fan.task("preCleanFDB")

        var_trig = [BaseFam.memo["%s/vardata" % member]]
        # For active chemistry, run prep_chem before vardata
        if ip.LCHEM:
            prep = fan.task("prep_chem").add(
                Trigger(var_trig))
            var_trig.append(prep)

        # Fetch first guess data
        fan.task("vardata").add(
            Event("hires"),
            Late("-s 00:05 -c +00:15"),
            If(test= not ip.OD_MODE,
               then= streamClass.sub_fs_fam(member, 1)),
            Trigger(var_trig))

        # Fetch first guess errors
        fan.task("fetcherr").add(
            ic.resources.joblim("ens_errors"),
            Trigger([BaseFam.memo["%s/fetcherr"  % member]]))

        # Long-window 4D-Var
        if nsplit4dwin > 0:
            tsk = fan.task("getoverlap").add(
                Variables({"NSUBWIN": nsplit4dwin}),
                Trigger(["odb", "fetcherr", "vardata:hires"]))
            ltrig_list.append("getoverlap")
            self.getoverlap = tsk
        else:
            self.getoverlap = None
            ltrig_list.append("vardata:hires")

        # Interpolate first guess to 4D-Var inner loop resolutions
        fan.task("lowres").add(
            Trigger(ltrig_list),
            If(test= ip.OD_MODE,
               then= ic.joblim(32, 4, 7400),
               otow= ic.resources.joblim("fc")))
        
        # Surface analysis
        self._surfaceAnalysis(fan, streamClass, member)

        # Analysis
        ready_4dvar = self.analysis(fan, streamClass, member)

        # Force invariant fields back to climatology
        forceinv = fan.task("forceinv").add(
            Trigger(["4dvar/ifstraj_999",
                     "4dvar/restart_999", 
                     "surf_anal"]))
        
        BaseFam.memo["%s/an" % member] = [ ready_4dvar , forceinv ]
        
        if member == 0:
            self.runner_zero(fan, streamClass, ready_4dvar)

    def runner_zero(self, fan, streamClass, ready_4dvar):
        """ Method to define the final section of the analysis family
            "an", which is not needed if member>0, where:
                fan         = node for family "an"
                streamClass = class for current stream
                ready_4dvar = event trigger which is set when the
                              fianl trajectory data is available
        """
        member = 0

        # Land microwave emissivity Kalman filter
        if streamClass.lemiskf:
            tsk = fan.task("emiskf").add(
                If(test= ip.OD_MODE, then= Variables(THREADS= 1)),
                Trigger(["4dvar"]),
                Variables(MEM= ip.MEM_BIG_SERIAL),
                streamClass.sub_fs_fam(member, 1))

        # Update surface pressure bias correction
        if streamClass.lcalc_psbias:
            fan.task("update_psbias").add(
                Trigger(ready_4dvar))

        # Update radiosonde temperature and relative humidity
        # bias correction
        if streamClass.lcalc_rstrhbias:
            fan.task("update_rstrhbias").add(
                Trigger(ready_4dvar))

        # Monitoring for passive data
        if streamClass.lmonitoring:
            add_prior = 20
            tsk = fan.task("monitoring").add(
                Trigger(["4dvar"]),
                Variables({"uptraj":      0,
                           "sat_monitor": "true"}),
                ic.resources.joblim("an"),
                ic.resources.priority(inc = add_prior),
                If(test= ip.LSMOS,
                   then= Variables({"THREADS": 16})))

    def _surfaceAnalysis(self, node, streamClass, member):
        """ Surface analysis, where:
                node        = node for surface analysis family
                streamClass = class for current stream
                member      = EDA member number
        """

        with node.family("surf_anal") as fsurf:
            surf_trig = ["odb", "preCleanFDB","4dvar/uptraj_0/ifstraj"]

            fsurf.add(Trigger(surf_trig),
                      If(test= ip.OD_MODE, 
                         then= Variables(THREADS= 4,
                                         NPES= 1,
                                         CPUTIME= 1500,
                                         ECF_FILES= ic.resources.home("an")),
                         otow= (ic.resources.joblim("sst"),
                                streamClass.sub_fs_fam(member, 1))),
                      Variables({"FSFAMILY": "surf_anal"}))

            # 2 metre temperature analysis
            fsurf.task("t2ana").add(
                If(test= ip.OD_MODE, then= Variables(CPUTIME=6000)),
                Variables({"mode": "t2m"}))

            # 2 metre relative humidity analysis
            fsurf.task("rh2ana").add(
                Trigger("t2ana == complete"),
                Variables({"mode": "rh2m"}),
                ic.joblim(0, 0, 3000, ip.OD_MODE))

            # Snow analysis
            fsurf.task("snow").add(
                Trigger("rh2ana == complete"),
                Variables("mode", "snow"),
                ic.resources.joblim("snow"),
                ic.joblim(1, 64, 10000, ip.OD_MODE))

            # Sea surface temperature analysis
            fsurf.task("sst").add(
                ic.joblim(0, 0, 1500, ip.OD_MODE))

            # Surface extended Kalman filter
            slwet_trig = ["sst", "snow"]
            if ip.LSEKF:
                if member == 0:
                    black_trig = "../black"
                else:
                    black_trig = "../../control/black"
                sekf_trig = ["rh2ana", black_trig]
                if ip.LUSE_SMOS and streamClass.lmonitoring and \
                    member == 0:
                    sekf_trig.append("../monitoring")

                tsk = fsurf.task("sekf").add(
                    ic.resources.joblim("an"),
                    Trigger(sekf_trig))
                    
                slwet_trig.append("sekf")

            # Soil moisture analysis
            fsurf.task("slwet").add(
                If(test= not ip.OD_MODE, 
                   then= Variables(MEM= ip.MEM_BIG_SERIAL)),
                Trigger(slwet_trig))

    def lw4dvar(self, node, streamClass, member, update):
        """ Long-window 4D-Var code at start of trajectory, where:
                node        = node for current update of trajectory
                streamClass = class for current stream
                member      = EDA member number
                update      = trajectory update number
        """

        mxup_traj = streamClass.mxup_traj
        nsplit4dwin = streamClass.nsplit4dwin

        with node.family("ifstrajs") as fifstrajs:

            # Task getoverlap sets variable NSUBWIN to the number of
            # sub-windows. On the first cycle, this will be 1;
            # on the second cycle, this will be 2; from the
            # nsplit4dwin'th cycle onwards, this will be nsplit4dwin
            getoverlap = self.getoverlap.get_abs_node_path()
            nsubwin = getoverlap + ":NSUBWIN"
            for subwin in range(1, nsplit4dwin + 1):
                subfam = "subtraj_%d" % subwin
                fifstrajs.family(subfam).add(
                    Variables({"ISUBWIN":     subwin }),
                    streamClass.sub_fs_fam(member, subwin),
                    Complete(nsubwin + " gt ./%s:ISUBWIN" % subfam),
                                    
                    # Sub-trajectory
                    finaltraj = Task("ifstraj").add(
                        Variables(mode=      "traj",
                                  subtraj=   subwin,),
                        If(not ip.OD_MODE, self.geometry),
                        If(test= subwin == 1 and update == mxup_traj,
                           then= Event("finalwave"))))
                                    
        # Merge sub-trajectories
        node.task("ifstmerge").add(Trigger("ifstrajs == complete"))
        ifsmin_trig = ["ifstmerge"]

        # Merge ODB CCMA databases
        if (update == 0):
            node.task("mergeodb_CCMA").add(
                          Trigger("ifstrajs == complete"))
            ifsmin_trig.append("mergeodb_CCMA")
        return ifsmin_trig
                    
    def analysis(self, node, streamClass, member):
        """ 4D-Var or 3D-Var analysis
            node        = position in suite definition tree
            streamClass = class for current stream
            member      = EDA member number
        """

        with node.family("4dvar") as fan:
            an_trig = ["odb", "vardata", "fetcherr", "lowres", "preCleanFDB"]
            if member == 0:
                an_trig.append("black")
            else:
                an_trig.append("../control/black")

            if streamClass.stream == "elda":
                    thrd = 8
            else:
                    thrd = 16
            fan.add(Trigger(an_trig),
                    If(test= ip.OD_MODE,
                       then= (ic.joblim("%NPES_AN%", thrd, 40000),
                              Variables(EMOS_SLEEP= "00", # ??? double-0
                                        VAR_DELAY= "00")),
                       otow= ic.resources.joblim("an")))

            inc_prior = 0
            add_prior = 20
            mxup_traj = streamClass.mxup_traj
            nsplit4dwin = streamClass.nsplit4dwin

            finaltraj = None
            # Loop over updates of the trajectory
            for update in range(mxup_traj + 1):
                traj_fam = "uptraj_%d" % update

                if ip.OD_MODE and update==mxup_traj: ftraj = fan
                else: 
                    ftraj = fan.family(traj_fam)
                    ftraj.add(Variables({"uptraj":    update,}),
                              ic.resources.priority(inc = inc_prior),
                              If(test= update > 0,
                                 then= Trigger("uptraj_%d == complete" % (update-1))))
                    
                titp = 91
                tisp = 93
                timp = 92
                if ip.OD_MODE: # well there mumst be another way! ??
                   if update==1:
                       tisp += 2
                       titp += 2
                       timp += 2
                   elif update==2:
                       tisp += 4
                       titp += 4
                       timp += 4

                # Long-window 4D-Var
                if nsplit4dwin > 0:
                    ifsmin_trig = self.lw4dvar(self, ftraj, streamClass, 
                                               member, update)

                # Trajectory for standard-window 4D-var
                else:
                    ifstraj = ftraj.task("ifstraj").add(
                        If(test= update==0, then= Variables(ECF_TRIES=1)),
                        If(test= ip.OD_MODE,
                           then= (Variables(USER_PRIORITY= titp), # 95 eeda 97 e
                                  If(test= update == mxup_traj,
                                     then= (Variables(uptraj=    update,),
                                            Trigger("uptraj_%d == complete" % (update-1)))))),
                        Variables({"mode":      "traj",}),
                        If(not ip.OD_MODE, self.geometry))
                    if update == mxup_traj:
                        finaltraj = ifstraj
                        ifstraj.add(
                            Event("finalwave"),
                            Trigger("../../surf_anal == complete"))
                    else:
                        ifsmin_trig = ["ifstraj"]
                        inc_prior += add_prior
                        add_prior = 1

                        # Save high resolution trajectory
                        ftraj.task("ifstsave").add(
                            Trigger("ifstraj == complete"),
                            If(test= ip.OD_MODE,
                               then= Variables(THREADS= 1,
                                               USER_PRIORITY= tisp),
                               otow= ic.resources.priority(inc = inc_prior)))

                # Minimization
                if update < mxup_traj:
                    ftraj.task("ifsmin").add(
                        Variables({"mode":     "min",
                                   "ADJMIN": "false"}),
                        If(test= ip.LOOPS,
                           then= Variables(OOPSRUN= "true")),
                        If(test= ip.OD_MODE,
                           then= Variables(USER_PRIORITY= timp),
                           otow= ic.resources.priority(inc = inc_prior)),
                        Trigger(ifsmin_trig))
                    inc_prior += add_prior
                if ip.OD_MODE: # well there mumst be another way! ??
                   try:
                       ftraj.delete_variable("PRIORITY")
                   except: pass

            # Generate type=an analysis at synoptic hours
            annpes = ip.NPES_999 # 96
            if ip.OD_MODE and streamClass.stream=="elda": 
                annpes = 24; inc_prior = 95
            
            tsk = fan.task("ifstraj_999").add(
                Trigger("uptraj_%d == complete" % (mxup_traj-1)),
                Variables({"mode":     "traj",
                           "uptraj":   999,
                           "NPES":     annpes}), # ip.NPES_999}),
                If(test= ip.OD_MODE,
                   then= Variables(USER_PRIORITY= titp),            # 97 00dc
                   otow= ic.resources.priority(inc = inc_prior)))
            if nsplit4dwin > 0:
                tsk.add(Variables({"subtraj":     1}),
                        streamClass.sub_fs_fam(member, 1))
                subwin = "/ifstrajs/subtraj_1"
            else:
                subwin = ""

            # Define a trigger to mark when the data from the final
            # trajectory is available
            finalTrajData_trig = finaltraj.fullname() + ":finalwave"

            # Submit manually only if task ifstraj_999 fails
            fan.task("restart_999").add(
                Trigger(finalTrajData_trig),
                ic.Defcomplete())

            # Return trigger to signal when the final trajectory data
            # is available
            return finalTrajData_trig

    def archiver(self, node):
        """ Archive analysis data from FDB into MARS, where
                node = position in suite definition tree
        """
        if ip.OD_MODE and "make" in node.fullname():
            return

        triggers = MemoTrigger()
        fdb = FdbTrigger()

        # Model level data
        node.add(# Model level data
            fdb_arch_task("anml", triggers, fdb, mem= ip.MEM_BIG_SERIAL),

            # Pressure level data
            fdb_arch_task("anpl", triggers, fdb),  

            # Surface data
            fdb_arch_task("ansfc", triggers, fdb), 

            # Wave data
            fdb_arch_task("anwave", triggers, fdb, add=ip.WAVE),

            # Data on isentropic surfaces
            fdb_arch_task("anil", triggers, fdb, add=ip.LISENTRPP))
        return triggers.get()

#======================================================================
#    Define class for feedback
#======================================================================

class FamFeedBack(FamAnalysis):
    """ Class for feedback """

    def __init__(self, obs, lims):
        """ constructor method, where:
                obs  = observations
                lims = absolute path for limits
        """
        super(FamFeedBack, self).__init__(obs, lims)
        self.geometry = None

    def content(self, node, fam, streamClass):  
        """ Define contents of family "fb", where:
                node        = position in suite definition tree
                fam         = name of family for current stream and hour
                streamClass = class for current stream
        """
        node.add(If(test= ip.OD_MODE and streamClass.lcalc_rstrhbias,
                    then= (Task("sync_rstrhbias").add( # e OK eeda ?
                        Variables(ECF_FILES= ic.resources.home("smsfiles"))))),
                 Variables(FSFAMILY= "an",
                           SUBFSFAMILY= "")) # ??? eda od
        mainPath, lagPath, add_ymd = add_ymds(node, fam)
        trig = "%s/an == complete %s" % (mainPath, add_ymd)

        streamClass.run_an(node, runner=self.runner, trig=trig,
                           kind="obs")

    def runner(self, node, member, streamClass):
        """ Method to define the content of family "fb", where:
                node        = position in suite definition tree
                member      = ensemble member number
                streamClass = class for current stream
        """
        ffb = node

        # Save files to ECFS
        tsk = ffb.task("fdbksave")
        if not ip.OD_MODE:
            tsk.add(ic.resources.priority("store"))

        if ip.OD_MODE and member==0:
            node.add(Variables(ECF_FILES=ic.resources.home("smsfiles")))

            ffb.task("biassave")
            ffeed = self.observations.call_feedback(ffb)
            if ffeed is not None:
                ffam = self.observations.archive_prepare(ffeed, streamClass)
                BaseFam.memo['feedback'] = ffam.fullname()
                tsk.add(Trigger([BaseFam.memo['feedback']]))
        elif member == 0:
            # Save bias files to ECFS
            ffb.task("biassave").add(ic.resources.priority("store"))

            # Prepare ODB for archiving
            ffam = self.observations.archive_prepare(ffb, streamClass)
            BaseFam.memo['feedback'] = ffam.fullname()
            tsk.add(Trigger([BaseFam.memo['feedback']]))

        # Observation departure statistics
        self.observations.obstat(ffb, [BaseFam.memo['feedback']],
                                 streamClass).add(
                InLimit(self.limits_ + "OBSTAT"))

        # Save wave files to ECFS
        if ip.WAVE:
            ffb.task("wavesave").add(
                If(test= not ip.OD_MODE,
                   then= ic.resources.priority("store")))

        # AEOLUS post-processing
        aeolus.inst.l2c(ffb)

#======================================================================
#    Define class for workstation jobs
#======================================================================

class FamWSJobs(BaseFam): 
    """ Class for workstation jobs """

    def __init__(self, obs, lims):
        """ constructor method, where:
                obs  = observations
                lims = absolute path for limits
        """
        super(FamWSJobs, self).__init__(lims)
        self.observations = obs
        self.count = 0

    def content(self, node, fam, streamClass):
        """ wsjobs family processing for a given stream, time and date,
            where:
              node        = node for "wsjobs" stream/time family
              fam         = name of stream/time family
              streamClass = class for current stream
        """

        if ip.REPEAT_SCOPE == "stream":
            node.add(Trigger(fam + ":YMD le ../lag/" + fam +
                             ":YMD and ../make/buildws == complete"),
                     ic.resources.onws())
        fclength = streamClass.fclength[fam]
        node.add(Variables({"FCLENGTH": fclength}))

        lastCycleInDay = fam == streamClass.famlist[-1]

        clean_trig = []
        log_trig = ["clean_ws"]
        if (ip.PLOT_INC or
            ip.PLOT_RMS or
            ip.WEBPLOTS and lastCycleInDay):

            clean_trig.append("plot")
            with node.family("plot") as fplot:
                mainPath, wsPath, add_ymd = add_ymds(node, fam, "/wsjobs")
                lagPath = mainPath.replace("/main", "/lag")

                # Plot analysis increment fields
                if ip.PLOT_INC:
                    an_path = mainPath + streamClass.get_path("/an")
                    fplot.task("pincr").add(
                        Trigger("(%s == complete and %s" % (an_path, add_ymd)))

                # Plot obstat for this cycle. This is switched off by
                # default, because obstat statistics for a number of cycles
                # produced by the offline dobstat package are more useful.
                # Plotting a single cycle here is useful for testing new
                # versions of the graphics software. The resulting plot
                # files are left on disk for 1 day and then deleted.
                fbPath = lagPath + streamClass.get_path("/fb")
                obmerge_trig = fbPath + "/obstat1/obstat_merge == complete"
                bias_trig = fbPath + "/biassave == complete"
                date_trig = " and %s:YMD == %s:YMD)" % (lagPath, wsPath) \
                          + " or (%s:YMD gt %s:YMD)" % (lagPath, wsPath)

                if ip.PLOT_RMS:
                    obstat_trig = "(" + obmerge_trig + date_trig
                    fplot.task("pobstat").add(
                        Trigger(obstat_trig),
                        ic.joblim(1, 1, 400))

                # Plot observation time series
                if ip.WEBPLOTS and lastCycleInDay:
                    obtime_trig = "(" + obmerge_trig + " and " \
                                      + bias_trig + date_trig
                    fobt = self.observations.obtime_run(fplot, 
                                    obtime_trig, streamClass)
                    fobt.inlimit(self.limits_ + "WSJOBS")

        # Calculate verify statistics
        hour = fam[-2:]
        if (ip.SCOR and fclength > streamClass.fchours
                                  and hour in ("00", "12")):
            verify_trig = "(../../lag/%s/archive == complete " % fam \
                        + "and ../../lag/%s:YMD == ../../wsjobs/%s:YMD)"\
                          % (fam, fam) \
                        + " or (../../lag/%s:YMD gt ../../wsjobs/%s:YMD)"\
                          % (fam, fam)
            with node.family("verify") as fverify:
                fverify.trigger(verify_trig)
                fverify.task("verify")
                if ip.WAVE:
                    fverify.task("wamverify")
            clean_trig.append("verify")

        # Send plots to web
        if ip.WEBPLOTS and lastCycleInDay:
            node.add(Family("web").add(
                    Trigger("plot == complete"),
                    Task("web_update")))
            log_trig.append("web")

        # Clean up disk space
        node.add(
            Task("clean_ws").add(
                Trigger(clean_trig)),
            logTask(trigs=log_trig))

#======================================================================
#    Define class to run forecast
#======================================================================

class FamForecast(BaseFam): # FamAnalysis):
    """ Class for forecast """

    def __init__(self, lims=None):
        """ constructor method, where:
                lims = absolute path for limits
        """
        super(FamForecast, self).__init__(lims)
        self._geometry()

    def content(self, node, fam, streamClass):  
        """ Define resources and run the forecast, where:
                node        = position in suite definition tree
                fam         = name of family for current stream and hour
                streamClass = class for current stream
        """
        node.add(ic.resources.account(node),
                 If(test= ip.OD_MODE,
                    then= (If(streamClass!="elda", Variables(FSFAMILY=  "fc",)),
                           If("bc" in fam, Variables(REINITIALIZE= "true")),
                           Variables(ECF_FILES= ic.resources.home("fc"),
                                     EMOS_BASE= streamClass.fchr[fam],
                                     SUBFSFAMILY= "",)),
                    otow= Variables({"FSFAMILY":  "fc",
                                     "HOUR":      streamClass.fchr[fam],
                                     "DELTA_DAY": streamClass.fcDeltaDay[fam]}))
                 )
         
        streamClass.run_fc(
            node, streamClass.fclength[fam], self.runner,
            longfc= streamClass.fclength[fam] > streamClass.fchours)
        
    def _geometry(self):
        """ Set up OASIS coupling geometry """

        if not ip.LCOUPLO4:
            return

        if self.geometry is None:
            cmd_fc = (ip.BINPATH + "calcgeometry.ksh" +
                    " -i " + str(ip.THREADS_FC) +
                    " -c " + str(ip.CTM_THREADS) + 
                    " -d " + str(ip.DRV_THREADS) +
                    " -I " + str(ip.NPES_FC) +
                    " -C " + str(ip.NPROC_CTM) +
                    " -D " + str(ip.NPROC_DRV) + " -m INT -p 64")
            self.geometry = Variables(TASK_GEOM= 
                subprocess.check_output(cmd_fc.split())[:-1])
 
    def archiver(self, node):
        """ Archive forecast data from FDB into MARS, where
                node = position in suite definition tree
        """

        mem = ip.MEM_BIG_SERIAL
        trg = MemoTrigger()
        fdb = FdbTrigger()
            
        node.add(
            # Model level data
            fdb_arch_task("ml", trg, fdb, mem, add=ip.LRMLP),
            # Pressure level data
            fdb_arch_task("pl", trg, fdb, mem, add=ip.LRPLP),
            # Surface data
            fdb_arch_task("sfc", trg, fdb, mem, add=ip.LRSUP),
            # Data on potential temperature levels
            fdb_arch_task("pt", trg, fdb, mem, add=ip.LRPTP),
            # Data on potential vorticity levels
            fdb_arch_task("pv", trg, fdb, mem, add=ip.LRPVP),
            # Data on height levels
            fdb_arch_task("hl", trg, fdb, mem, add=ip.LRHLP))
        return node

    def runner(self, node, fclength, member, streamClass, longfc=False):
        """ Fetch initial data and run a forecast, where
                node        = position in suite definition tree
                fclength    = length in hours of forecast
                member      = ensemble member number
                streamClass = class for current stream
                longfc      = True for a long forecast
        """

        if ip.OD_MODE:
            if streamClass != "elda": node.add(Variables(FSFAMILY= "fc")) # eda
        node.add(Variables({"FCLENGTH": fclength}),)

        key = "%s/an" % member
        if "make" in node.fullname():
            trig = None
            if ip.OD_MODE:
                fclength = 15
                node.task("clean_fc").add(
                    Trigger("model eq complete"),
                    Variables(DELTA_DAY=-2,
                              ECF_FILES= ic.resources.home("smsfiles"),
                              FSFAMILY= "fc"))
        elif key in BaseFam.memo.keys():
            trig = BaseFam.memo[key]
        elif "ready_4dvar" in BaseFam.memo.keys():
            trig = BaseFam.memo["ready_4dvar"]

        node.add(Trigger(trig))

        # Fetch initial data
        tsk = node.task("getfcdata").add(
            If(test= not ip.OD_MODE,
               then= Variables({"MEM": ip.MEM_BIG_SERIAL})))

        # Active chemistry
        if ip.LCHEM:
            node.task("prep_chem")
            tsk.trigger("prep_chem == complete")

        # Fetch persistence sea surface temperature
        node.task("getpersSST").add(
            Trigger(["getfcdata"]),
            If(test= ip.OD_MODE,
               then= ic.joblim(4, 2, 1000),
               otow= ic.resources.joblim("persSST")),
            Variables({"SSTLEN": fclength,
                       "SSTINT": 1}))

        # Run forecast model
        node.task("model").add(
            Trigger(["getpersSST"]),
            Meter("step", -1, fclength),
            If(not ip.OD_MODE, self.geometry),
            If(test= longfc,
               then= ic.resources.joblim("fclong"),
               otow= ic.resources.joblim("fc")))

        return node

#======================================================================
#    Define class to run long forecast
#======================================================================

class FamLongForecast(FamForecast):
    """ Class for long forecast """

    def __init__(self, lims=None):
        """ constructor method, where:
                lims = absolute path for limits
        """
        super(FamLongForecast, self).__init__(lims)

    def content(self, node, fam, streamClass):  
        """ Define resources and run the forecast, where:
                node        = position in suite definition tree
                fam         = name of family for current stream and hour
                streamClass = class for current stream
        """
        node.add(Variables({"FSFAMILY": "fc"}),
                 InLimit(self.limits_ + "FCLONG"))

        streamClass.run_fc(node, streamClass.longfclength[fam],
                           self.runner, longfc = True)

#======================================================================
#    Define class to run at start-up time
#======================================================================

class Make(FamAnalysis): # Forecast):
    """ Class to run at start-up time """

    def __init__(self):
        super(Make, self).__init__(None)
        self.libraries = il.Library()
        self.path_bins = None

        # Make family is of stream LWDA, unless this is an ensemble
        # data assimilation only experiment
        if ip.ENDANENS > 0 and not ip.LOWNEDA:
            self.makeStream = ist.StreamELDA()
        else:
            self.makeStream = ist.StreamLWDA()

        # Set make family time to 1 cycle before first cycle time.
        # If both EDA and deterministic analyses are running in the same
        # experiment, we need to go back 2*EDA_PERIOD_4D hours
        if ip.LOWNEDA and not ip.OD_MODE:
            self.makeELDA = ist.StreamELDA()
            self.makeFamilyTime = self.makeELDA.makeTime
        else :
            self.makeFamilyTime = self.makeStream.makeTime

        self.main_trig = []

    def main_trigs(self):
        return self.main_trig

    def add_ymd_hour(self, node):
        """ Add date variables and save logfiles, if date-repeat is by
            stream, where:
                node = position in suite definition tree
        """

        ymd = int(self.makeFamilyTime.strftime("%Y%m%d"))
        hour = "%02d" % (self.makeFamilyTime.time().hour)
        node.add(Variables(YMD=              ymd,
                           HOUR=             hour),
                 logTask(self.logs_trigger()))

    def _tsetup(self, node): # RD
        """ Set up experiment filesystem, where:
                node = position in suite definition tree
        """
        node.task("createfws").add(
            Variables({"ECF_TRIES": 2}),
            ic.resources.onws())
        
        return node.task("setup").add(
            Trigger("createfws==complete"))

    def content(self, node, startup=True):
        """ Set up filesystems, links, and constants, and build
            libraries and binaries, where:
                node    = position in suite definition tree
                startup = True before the first cycle
        """

        node.add(self.makeStream.set_streamvars())
        if not startup:
            return None

        # Start-up time only:
        if ip.OD_MODE:
            node.add(Variables(DELTA_DAY= -1, EMOS_BASE= 18, FSFAMILY= "fc"))

        # Set up experiment directories
        tsetup = self._tsetup(node)
        links_trig = [tsetup.name()]

        # Build libraries on supercomputer
        libs = self.libraries.make_libs(node, trigger=[tsetup])
        if libs is not None:
            self.main_trig.append(libs.fullname())
            links_trig.append(libs.name())

        # Optional set up for AEOLUS
        aeolus.inst.get_aeolus(node, links_trig)

        # Set up links
        links = node.task("links").add(
            Trigger(links_trig))

        rsdl = node.task("rsbias_datalinks").add(
            Variables(FSFAMILY= "an"),
            Trigger(["links"]))

        datal = node.task("datalinks").add(
                Trigger(["links"]))
        bins_trig = [links, rsdl, datal, libs]

        # Build OOPS libraries on supercomputer
        if ip.LOOPS:
            liboops = self.libraries.make_oopsLibs(node, 
                trigger1 = [tsetup], trigger2 = links.fullname())
            if liboops is not None:
                bins_trig.append(liboops)
                self.main_trig.append(liboops.fullname())

        # Build binaries on supercomputer
        fbins = self.libraries.build_bins(node, bins_trig)

        if fbins is not None:
            path = fbins.fullname()
            self.path_bins = path
            self.add_to_logs.append(path)
            self.main_trig.append(path)

        # Prepare libraries and build binaries on workstation
        if ip.BUILDWS:
            self.add_to_logs.append("buildws")
            self.libraries.ws_build(node)

        # Set up wave analysis constants
        if ip.WAVE:
            node.task("wconst").add(
                Trigger("bins/wamabs == complete"),
                ic.joblim(1, 16, 10000), # 10000 eda make
                Variables({"EC_SMT":  "no",}))
            self.main_trig.append("make/wconst")
            self.add_to_logs.append("wconst")

        return None

#======================================================================
#    Define class to make the initial data
#======================================================================

class MakeIDATA(Make):
    """ Class to make the initial data """

    def __init__(self):
        super(MakeIDATA, self).__init__()

    def content(self, node, startup=True):
        """ Set up filesystems, links, and constants, build libraries
            and binaries, and prepare the initial data, where:
                node    = position in suite definition tree
                startup = True before the first cycle
        """

        super(MakeIDATA, self).content(node, startup)
        
        if not ip.MAKE_IDATA:
            return

        # Fetch initial data, run short forecast and archive data
        trig_list = ["datalinks",
                     "bins/prepdata", 
                     "bins/ifs",
                     "rsbias_datalinks", ]
        if ip.WAVE:
            trig_list.append("wconst")

        # Number of initial data steps depends on how the long
        # windows overlap
        idsteps = self.makeStream.period_bg / self.makeStream.period_4d
        for numini in range ( idsteps ):
            hdiff = (numini + 1) * self.makeStream.period_4d - \
                    self.makeStream.delta_fc
            idTime = self.makeStream.startTime - \
                     timedelta(hours = hdiff)
            ymd = int(idTime.strftime("%Y%m%d"))
            hour = "%02d" % (idTime.time().hour)

            loop_trig = trig_list
            if numini > 0:
                loop_trig.append("inifam_%d" % numini)

            ifam = node.family("inifam_%d" % (numini + 1)).add(
                Trigger(loop_trig),
                Variables(NUMINI=   numini,
                          YMD=      ymd,
                          HOUR=     hour,
                          INIBEGINDATE= ip.INIBEGINDATE,
                          INIBEGINHOUR= ip.INIBEGINHOUR,
                          FSFAMILY= "fc"))

            inifam = self._initial_data(ifam, self.makeStream)

        self.add_to_logs.append(ifam.name())
        self.main_trig.append("make/inifam_%d/%s/fc" % (idsteps,inifam.name()))

        # If running both data assimilation and ensemble data
        # assimilation in the same experiment, prepare the initial data
        # for the ensemble data assimilation
        if ip.LOWNEDA and not ip.OD_MODE:
            for numini in range ( idsteps ):
                hdiff = (numini + 1) * self.makeELDA.period_4d - \
                        self.makeELDA.delta_fc
                idTime = self.makeELDA.startTime - \
                         timedelta(hours = hdiff)
                ymd = int(idTime.strftime("%Y%m%d"))
                hour = "%02d" % (idTime.time().hour)

                loop_trig = trig_list
                if numini > 0:
                    loop_trig.append("inifam_eda_%d" % numini)

                ifam = node.family("inifam_eda_%d" % (numini + 1)).add(
                    Trigger(loop_trig),
                    Variables(NUMINI=   numini,
                              YMD=      ymd,
                              HOUR=     hour,
                              FSFAMILY= "fc"))

                inifam = self._initial_data(ifam, self.makeELDA)

            self.add_to_logs.append(ifam.name())
            self.main_trig.append("make/inifam_eda_%d/%s/fc" % \
                                  (idsteps,inifam.name())) 

        return None    

    def _initial_data(self, node, makeStream):
        """ Fetch initial data and run short forecast, where
                node       = position in suite definition tree
                makeStream = class instance for make family stream
        """
        # Is this the ensemble data assimilation case?
        eda = makeStream.stream == "elda"
        initial_fam = "initial"
        if eda and not ip.OD_MODE:
            initial_fam += "_eda"

        with node.family(initial_fam) as fidata:

            makeStream.fetch(fidata, mkffam=not ip.OD_MODE)

            # Run short forecast
            if ip.OD_MODE:
                ffc = node.family("fc").add(
                    Variables(# EMOS_BASE= hour, # warn 06 for eda make???
                              FSFAMILY= "fc",
                              SUBFSFAMILY= "",),
                    Trigger(initial_fam + " eq complete"))
            else:
                ffc = fidata.family("fc")
                ffc.trigger("fetch == complete")

            makeStream.run_fc(ffc, makeStream.fchours,
                              FamForecast().runner)

            # Archive data
            self.archive(fidata)
            return fidata

    def archive(self, node):
        """ Archive data, where:
                node = position in suite definition tree
        """
        if not ip.DO_ARCHIVE or ip.OD_MODE:
            return

        with node.family("archive") as farch:
            farch.trigger("fc == complete")
            archiveTime = self.makeStream.makeTime
            ymd = int(archiveTime.strftime("%Y%m%d"))
            hour = "%02d" % (archiveTime.time().hour)
            farch.add(Variables({"YMD":      ymd,
                                 "HOUR":     hour,}),
                      ic.resources.priority("store"))
            self.archiver(farch)

#======================================================================
#    Define dummy class for OD version of the Make class
#======================================================================

class  MakeOD(MakeIDATA):
    def __init__(self):
        super(MakeOD, self).__init__()
        self.libraries = il.LibraryOD()

    def _tsetup(self, node): # RD
        tsk = Task("setup")
        node.add(tsk)
        return tsk

    def add_ymd_hour(self, node):
        pass

    def arch(self, node):
        pass

def logTask(trigs=None, top_trigs=None):
    """ a method to add logfile tasks in rd mode, simpler than inc_common """

    return (Task("logfiles").add(Trigger(trigs)),
            Trigger(top_trigs))
