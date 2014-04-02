#!/usr/bin/env python

""" inc_stream.py - module for stream-related classes """

from datetime import datetime, timedelta
import parameters as ip
import inc_common as ic
from inc_common import Variables, Trigger, InLimit, \
    Task, Family, Event, Meter, Label, Late, If

#########################################################
#                                                       #
# Define class for Long-window data assimilation stream #
#                                                       #
#########################################################

MEMBER = "/member" # emos sets it to /elda

class StreamLWDA(object):
    """ Long-window data assimilation stream """

    def __init__(self):

        # Find the datetime, as yyyymmddhh, for the first and last cycle
        firstCycle = str( ip.INIBEGINDATE ) + str( ip.INIBEGINHOUR )
        self.startTime = datetime.strptime(firstCycle, "%Y%m%d%H")
        lastCycle = str( ip.INIENDDATE ) + str( ip.LAST_HOUR )
        self.endTime   = datetime.strptime(lastCycle, "%Y%m%d%H")
        self.firstHour = self.startTime.time().hour

        # Window-related variables
        self.period_4d        = ip.PERIOD_4D
        self.step             = self.period_4d
        self.window_length_4d = ip.WINDOW_LENGTH_4D
        self.window_offset_4d = ip.WINDOW_OFFSET_4D
        self.period           = ip.PERIOD
        self.period_bg        = ip.PERIOD_BG
        self.step_bg          = ip.STEP_BG
        self.fchours          = self.window_length_4d + self.period
        self.length           = 0
        self.fcnpes           = 0

        # delta_fc is the difference in hours between the basetime and
        # the forecast start time for cycling
        self.delta_fc = self.period_bg - self.step_bg - \
                        self.window_offset_4d

        # Stream-related variables
        self.stream       = "lw"
        self.streamName   = "LWDA"
        self.edfamily     = "false"

        # 4D-Var variables
        self.mxup_traj       = ip.MXUP_TRAJ
        self.lemiskf         = ip.LEMISKF
        self.lcalc_psbias    = ip.LCALC_PSBIAS
        self.lcalc_rstrhbias = ip.LCALC_RSTRHBIAS
        self.lmonitoring     = ip.LMONITORING

        # Ensemble data assimilation variables
        self.endanens = 0
        self.endanensodb = 0
        self.endanensfclong = 0
        self.iniendanens = 0
        self.endaset = [""]

        # Long-window 4D-Var variables
        self.nsplit4dwin = ip.NSPLIT4DWIN

        # Make family variables
        self.makeTime = self.startTime - timedelta(hours=self.period_4d)

        # Define dictionary of forecast lengths
        self.fclengthDict = {"FC00_HR": ip.FC00_HR,
                             "FC06_HR": ip.FC06_HR,
                             "FC12_HR": ip.FC12_HR,
                             "FC18_HR": ip.FC18_HR}

        self.fgTrigger = {}
        self.ensFetchTrigger = {}
        self.prefix = "" # prepare for ENDA where relative triggers needs one more level, ../

        self.fclength = {}
        self.fchr = {}
        self.fcDeltaDay = {}
        self.longfclength = {}

    def __str__(self):
        return "%s %s" % ( self.streamName , self.stream)

    def active(self): # LWDA
        """ Will this stream be active or passive? """

        if ip.ENDANENS > 0 and not ip.LOWNEDA:
            return False
        return not ip.ED_ONLY

    def set_famlist(self):
        """ Derive list of analysis hours for stream type """
        if self.startTime.date() == self.endTime.date():
            firstHourInDay = self.firstHour
            lastHourInDay = self.endTime.time().hour
        else:
            lastHourInDay = 23
            nextHour = self.firstHour
            while nextHour < 24 :
                nextHour += self.step
            firstHourInDay = nextHour % 24

        hourlist = []
        for fam in range(firstHourInDay, lastHourInDay + 1, self.step) :
            hourlist.append("%s%02d" % (self.stream, fam))
        self.famlist = hourlist

    def set_streamvars(self, fam=None):
        """ Set stream-dependent variables, where
                node        =  position in suite definition tree
        """

        return Variables({
            "STREAM":           self.streamName,
            "EDFAMILY":         self.edfamily,
            "PERIOD_4D":        self.period_4d,
            "WINDOW_LENGTH_4D": self.window_length_4d,
            "WINDOW_OFFSET_4D": self.window_offset_4d,
            "MXUP_TRAJ":        self.mxup_traj})

    def set_ymds(self):
        """ Derive start and end YMD for stream type and analysis hour """
        # Start and end year/month/day as datetime variables
        self.startymd = {}
        self.endymd = {}

        # Start and end year/month/day as YYYYMMDD integers
        self.startYMD = {}
        self.endYMD = {}

        for fam in self.famlist:
            hour = int(ic.only_num(fam))
            self.startymd[fam] = self.startTime.replace(hour = hour)
            self.endymd[fam] = self.endTime.replace(hour = hour)
            if self.startymd[fam] < self.startTime:
                self.startymd[fam] += timedelta(days=1)
            if self.endymd[fam] > self.endTime:
                self.endymd[fam] -= timedelta(days=1)

            self.startYMD[fam] = int(self.startymd[fam].strftime("%Y%m%d"))
            self.endYMD[fam] = int(self.endymd[fam].strftime("%Y%m%d"))

    def set_fclengths(self):
        """ Define length in hours of forecast for each stream type
            and analysis hour.

            A separate long forecast will also need to be defined if
            a long forecast is requested at the analysis family time, but
            this is not the last synoptic time in the 4D-Var window (from
            which the short cycling forecast starts).
        """

        for fam in self.famlist:
            hr = ic.only_num(fam)

            longfchr = "FC%s_HR" % hr
            self.longfclength[fam] = 0

            # for long-window 4D-Var, the forecast starts from the last
            # synoptic hour in the 4D-Var window
            if self.delta_fc != 0:
                ihr = int(hr) + self.delta_fc
                hr = "%02d" % (ihr % 24)
                self.fcDeltaDay[fam] = ihr / 24

                # Is a separate long forecast needed?
                if self.fclengthDict[longfchr] > self.period_4d:
                    self.longfclength[fam] = self.fclengthDict[longfchr]
            else:
                self.fcDeltaDay[fam] = 0

            self.fchr[fam] = hr
            fchr = "FC%s_HR" % hr
            if self.fclengthDict[fchr] > self.fchours:
                self.fclength[fam] = self.fclengthDict[fchr]
            else:
                self.fclength[fam] = self.fchours

    def set_fgParams(self):
        """ Define parameters needed to calculate first guess triggers
        """

        self.reinitialize = {}
        self.fgStream = {}
        self.deltaHourFg = {}

        # By default, the first guess is taken from the previous 
        # cycle's forecast of the current stream
        for fam in self.famlist:
            self.reinitialize[fam] = "false"
            self.fgStream[fam] = self.stream
            self.deltaHourFg[fam] = ip.PERIOD_4D

    def set_prevParams(self, allFams):
        """ Define parameters related to previous cycle

            where allFams = complete list of families
        """

        self.prevFam = {}
        self.prevCond = {}
        self.prevYMD = {}

        for fam in self.famlist:
            prevTime = self.startymd[fam] - \
                       timedelta(hours = self.deltaHourFg[fam])
            prevHour = "%02d" % (prevTime.time().hour)
            prevFamily = self.fgStream[fam] + prevHour
            if prevFamily in allFams:
                self.prevFam[fam] = prevFamily

                # Does the previous cycle have the same date
                # as this cycle?
                if prevTime.date() < self.startymd[fam].date():
                    self.prevCond[fam] = ">="
                    self.prevYMD[fam] = "YMD-1"
                else:
                    self.prevCond[fam] = ">"
                    self.prevYMD[fam] = "YMD"
            else:
                self.prevFam[fam] = None

    def set_fgTriggers(self): # LWDA
        """ Calculate the first guess data triggers for each analysis
            hour for this stream. Also calculate the trigger for task
            ens_fetch_fields.
        """

        self.fgTrigger = {}

        for fam in self.famlist:
            # For the delayed cut-off or early delivery stream, the first 
            # guess comes from the previous delayed cut-off cycle's forecast.
            #
            # Also make sure that the corresponding analysis is complete, to
            # ensure that the emissivity and bias correction files have been
            # updated.
            if self.prevFam[fam] != None:
                prevFamPath = "../../" + self.prevFam[fam]
                famPath = "../../" + fam

                trigger = "(%s:YMD %s %s:YMD)"\
                          % (prevFamPath, self.prevCond[fam], famPath)
                trigger += " or ((%s:YMD == %s:%s)"\
                           % (prevFamPath, famPath, self.prevYMD[fam])
                trigger += " and %s/fc/model:step >= %d"\
                           % (prevFamPath,self.deltaHourFg[fam])
                trigger += " and %s/an == complete)" % (prevFamPath)
                self.fgTrigger[fam] = trigger
            else:
                self.fgTrigger[fam] = None

    def set_fgErrTriggers(self, allFams):
        """ Calculate first guess error triggers, where
                allFams = complete list of families
           
            A first guess error trigger is needed for the fetcherr task
            if:
            LEDA_ERRORS_IN == False:
                Randomisation errors, the first guess error is 
                calculated in the first minimization of the previous
                cycle
            LOWNEDA == True:
                First guess errors are calculated in a tightly-coupled
                Ensemble Data Assimilation. The first guess error
                calculation is the final step of the previous EDA cycle
        """

        self.fgErrTrigger = {}
        fgErrTriggerNeeded = True
        waitFor = "ifsmin"

        if ip.LOWNEDA:
            # Use own EDA errors in tightly coupled experiment
            deltaHour = ip.EDA_PERIOD_4D
            famroot = "elda"
        elif not ip.LEDA_ERRORS_IN:
            # Randomisation errors
            deltaHour = ip.PERIOD_4D
            famroot = self.stream
        elif not ip.LSES_EDA:
            # Type=ses radiation errors missing from EDA file (the EDA
            # was run with a cycle before 39r1)
            deltaHour = ip.PERIOD_4D
            famroot = self.stream
            waitFor = "4dvar"
        else:
            fgErrTriggerNeeded = False

        for fam in self.famlist:
            if not fgErrTriggerNeeded:
                self.fgErrTrigger[fam] = None
            else:
                if not ip.LOWNEDA and self.reinitialize[fam] == "true":
                    deltaHour = self.deltaHourFg[fam]
                    famroot = self.fgStream[fam]

                prevTime = self.startymd[fam] - timedelta(hours=deltaHour)
                prevHour = "%02d" % (prevTime.time().hour)
                prevFam = famroot + prevHour
                prevFamPath = "../../" + prevFam
                famPath = "../../" + fam

                # Does the previous cycle have the same date as this cycle?
                if prevFam in allFams and prevFam != fam :
                    if prevTime.date() < self.startymd[fam].date():
                        condition = ">="
                        prevYMD = "YMD-1"
                    else:
                        condition = ">"
                        prevYMD = "YMD"

                    fix = ""
                    if "elda" in prevFam:
                        fix += "/control" # ??? please
                    if waitFor == "ifsmin":
                        cond = "%s/an%s/4dvar/uptraj_0/ifsmin == complete" \
                            % (prevFamPath, fix)
                    else:
                        cond = "%s/an%s/4dvar == complete" \
                            % (prevFamPath, fix)

                    trigg = "(%s and (%s:YMD == %s:%s)) or (%s:YMD %s %s:YMD)"\
                        % (cond, 
                           prevFamPath, famPath, prevYMD, 
                           prevFamPath, condition, famPath)

                    self.fgErrTrigger[fam] = trigg
                else:
                    self.fgErrTrigger[fam] = None

    def sub_fs_fam(self, member, subw=0):
        subfsFam = ""
        if self.endanens > 0:
            subfsFam = self.endaset[member] # "/control"
        if self.nsplit4dwin > 0 and subw > 0:
            subfsFam += "/subwindow_%d" % subw 
        if subfsFam != "":
            return Variables({"SUBFSFAMILY": subfsFam})
        return None

    def calc_eda_statistics(self, node, trigs, inlimit):
        pass

    def calc_jb_statistics(self, node, inlimit):
        pass

    def err_save(self, node, trigs=None):
        pass

    def obs_fetch_fields(self, node, fam, trig): return None

    def fetch(self, node, member=0, mkffam=True):
        """ Fetch initial data, where:
                node     = location in suite definition tree
                member   = ensemble member
                mkffam   = True if family 'fetch' is to be defined
        """
        if mkffam:
            ffetch = node.family("fetch")
        else:
            ffetch = node

        ffetch.add(Variables({"MEMBER": member}))

        ffetch.task("getini").add(
               ic.resources.priority("fetch"))
        
        ffetch.task("inidata_paral").add(
            Trigger("getini==complete"),
            Variables(LFPART1= 1,
                      LFPART2= 0),
            ic.resources.joblim("ini"))

        ffetch.task("inidata_serial").add(
            Trigger("inidata_paral==complete"),
            Variables(LFPART1= 0,
                      LFPART2= 1))
        
        if ip.WAVE:
            ffetch.task("wavini").add(
                ic.resources.priority("fetch"),
                ic.resources.joblim("wavini"))

            if not ip.INIWAVE:
                ffetch.task("wcold").add(
                    Trigger("inidata_serial==complete"))

    def run_ref(self, node, fam, member=0): # LWDA
            ref = node
            memo = dict()
            # First guess triggers
            var = ref.task("vardata")
            memo["%s/vardata" % member] = var.fullname()

            pos = node.fullname().find("main") # guess absolute path, extract main
            main = node.fullname()[:pos] + "main"

            if self.fgTrigger[fam] == None:
                var.defstatus("complete")
            else:
                fg_trig = self.fgTrigger[fam].replace("<main>", main)
                if self.endanens > 0:
                    endafam = self.endaset[member]
                    fg_trig = fg_trig.replace("/memberxx", endafam)
                if ip.REPEAT_SCOPE == "stream":
                    var.complete(fg_trig)
                if ip.OD_MODE and "12dc" in fam:
                    var.complete(ic.psel() + "/main/fc/model:step ge 9 or " +
                                 ic.psel() + "/main/fc/model eq complete")

            # First guess error triggers:
            fet = ref.task("fetcherr")
            memo["%s/fetcherr" % member] = fet.fullname()

            if self.fgErrTrigger[fam] == None:
                fet.defstatus("complete")
            else:
                fgErr_trig = self.fgErrTrigger[fam].replace("<main>", main)
                    
                if ip.REPEAT_SCOPE == "day":
                    pos = fgErr_trig.rfind("and")
                    fgErr_trig = "(" + fgErr_trig[pos+3:]
                fet.complete(fgErr_trig)

            return memo

    def run_an(self, node, runner, add=None, member=0, trig=None, kind=None): # LWDA
        endafam = self.endaset[member]
        if trig is not None:
            trig = trig.replace("memberxx", endafam)

        node.add(add, 
                 self.sub_fs_fam(member, 1), # found with fb, is it OK with an ?
                 Variables(MEMBER= member),
                 Trigger(trig))        
        return runner(node, member, self)

    def run_fc(self, node, fclength, runner, add=None, member=0, longfc=False):
        """ Stream-dependent wrapper task for running forecast model,
            where:
                node     = location in suite definition tree
                fclength = length in hours of forecast
                runner   = method for running forecast model
                add      = parameters to add to node
                member   = ensemble member
                longfc   = True for long forecast
        """

        endafam = self.endaset[member]
        node.add(add, 
                 Variables({"MEMBER": member}),                 
                 self.sub_fs_fam(member, 1)) # Long-window 4D-Var
        log_trig = runner(node, fclength, member, self, longfc)
        return log_trig

    def get_path(self, add=""):
        return add

#======================================================================
#    Define class for Early Delivery stream
#======================================================================

class StreamED(StreamLWDA):
    """ Early delivery """

    def __init__(self):
        super(StreamED, self).__init__()

        # Window-related variables
        self.period_4d        = self.period
        self.step             = ip.ED_PERIOD
        self.firstHour        = ip.REINIHOUR
        self.window_length_4d = self.period
        self.window_offset_4d = self.period / 2
        self.fchours          = self.window_length_4d
        self.delta_fc         = 0

        # Stream-related variables
        self.stream       = "ed"
        self.streamName   = "DA"
        self.edfamily     = "true"
 
        # 4D-Var variables
        self.mxup_traj       = ip.ED_MXUP_TRAJ
        self.lemiskf         = False
        self.lcalc_psbias    = False
        self.lcalc_rstrhbias = False
        self.lmonitoring     = False

        # Long-window 4D-Var variables
        self.nsplit4dwin = 0

        # Define dictionary of forecast lengths
        self.fclengthDict = {"FC00_HR": ip.ED_FC00_HR,
                             "FC06_HR": ip.ED_FC06_HR,
                             "FC12_HR": ip.ED_FC12_HR,
                             "FC18_HR": ip.ED_FC18_HR}

    def active(self): # ed - DA - OPER
        """ Will this stream be active or passive? """
        return ip.ED_ONLY or ip.IFSMODE == "early_delivery"

    def set_fgParams(self):
        """ Define parameters needed to calculate first guess triggers
        """

        self.reinitialize = {}
        self.fgStream = {}
        self.deltaHourFg = {}

        # If there are multiple early delivery cycles for each
        # delayed cut-off cycle, then only the first early delivery
        # cycle will start from a delayed cut-off forecast, with
        # REINITIALIZE=true. The subsequent early delivery cycles 
        # will take their first guess from the previous early
        # delivery cycle, with REINITIALIZE=false.
        for fam in self.famlist:
            hour = int(ic.only_num(fam))
            if ((ip.ED_PERIOD < ip.PERIOD_4D) and 
                (hour % ip.PERIOD_4D > 0)):
                self.reinitialize[fam] = "false"
                self.fgStream[fam] = self.stream
                self.deltaHourFg[fam] = self.period_4d
            else:
                self.reinitialize[fam] = "true"
                self.fgStream[fam] = "lw"
                self.deltaHourFg[fam] = ip.PERIOD_4D

#======================================================================
#    Define class for Ensemble Data Assimilation stream
#======================================================================

class StreamELDA(StreamLWDA):
    """ Ensemble Data Assimilation """

    def __init__(self):
        super(StreamELDA, self).__init__()
        self.prefix = "../" # prepare for ELDA where relative triggers needs one more level, ../

        # If both deterministic and ensemble data assimilations are
        # being run simultaneously, offset the start time for the first
        # EDA cycle
        if ip.LOWNEDA:
            self.startTime = self.startTime - \
                             timedelta(hours = ip.EDA_PERIOD_4D)
            self.endTime = self.endTime - \
                           timedelta(hours = ip.EDA_PERIOD_4D)

        self.firstHour = self.startTime.time().hour
        self.period_4d = ip.EDA_PERIOD_4D
        self.step      = self.period_4d

        self.stream     = "elda"
        self.streamName = "ELDA"

        self.endanens       = ip.ENDANENS
        self.iniendanens    = ip.INIENDANENS
        self.endanensodb    = ip.ENDANENSODB
        self.endanensfclong = ip.ENDANENSFCLONG
        self.mxup_traj      = ip.EDA_MXUP_TRAJ

        self.window_length_4d = ip.EDA_WINDOW_LENGTH_4D
        self.window_offset_4d = ip.EDA_WINDOW_OFFSET_4D
        self.fchours = self.window_length_4d + self.period / 2

        self._eda_families()
        self.fgTrigger = {}
        self.ensFetchTrigger = {}

    def active(self): # ELDA
        return not ip.ED_ONLY and ip.ENDANENS > 0

    def _eda_families(self):
        """ Derive the lists of EDA families """

        self.endaset = ["/control"]
        for member in range(1, ip.ENDANENS + 1):
            self.endaset.append(MEMBER + "%02d" % member)

        self.endaodbset = ["/control"]
        for member in range(1, ip.ENDANENSODB + 1):
            self.endaodbset.append(MEMBER + "%02d" % member)

        self.jbset = ["/jb_control"]
        for member in range(1, ip.N_BGMEMBERS + 1):
            self.jbset.append("/jb_member%02d" % member)

    def ini_fetch(self):
        """ Construct list of initial data fetch families """

        if self.iniendanens < self.endanens:
            self.iniendanens = 0
        elif self.iniendanens > self.endanens:
            self.iniendanens = self.endanens

        iniset = ["control"]
        for member in range(1, self.iniendanens + 1):
            iniset.append(MEMBER[1:] + "%02d" % member)
        return iniset

    def set_edavars(self):
        """ Add Ensemble Data Assimilation variables to node """
        return Variables({"PERIOD_4D": ip.EDA_PERIOD_4D})

    def set_fgParams(self):
        """ Define parameters needed to calculate first guess triggers
        """

        self.reinitialize = {}
        self.fgStream = {}
        self.deltaHourFg = {}

        # By default, the first guess is taken from the previous 
        # cycle's forecast of the current stream
        for fam in self.famlist:
            self.reinitialize[fam] = "false"
            self.fgStream[fam] = self.stream
            self.deltaHourFg[fam] = ip.EDA_PERIOD_4D

    def set_fgTriggers(self): # ELDA
        """ Calculate the first guess data triggers for each analysis
            hour for this stream. Also calculate the trigger for task
            ens_fetch_fields.
        """

        self.fgTrigger = {}
        self.ensFetchTrigger = {}

        for fam in self.famlist:
            # For the ensemble data assimilation, the first guess comes 
            # from its own previous cycle's forecast.
            #
            # Also make sure that the corresponding control analysis is
            # complete, to ensure that the emissivity and bias correction
            # files have been updated.
            if self.prevFam[fam] != None:
                prevFamPath = "<main>/" + self.prevFam[fam]
                famPath = "<main>/" + fam

                # When the suite definition is expanded, replace
                # 'memberxx' with the appropriate EDA member name
                trigger = "%s/fc%sxx/model:step >= %d"\
                    % (prevFamPath, MEMBER, self.deltaHourFg[fam])
                trigger += " and %s/an/control == complete" % (prevFamPath)

                # ymd condition may be hidden on the right side of the screen
                trigger = "(%s and (%s:YMD == %s:%s)) or (%s:YMD %s %s:YMD)"\
                    % (trigger, 
                       prevFamPath, famPath, self.prevYMD[fam],
                       prevFamPath, self.prevCond[fam], famPath)

                self.fgTrigger[fam] = trigger

                # Task ens_fetch_fields cannot run until the previous
                # cycle's task is complete
                trigger = "../%s/ens_fetch_fields == complete" \
                                            % (self.prevFam[fam])
                trigger = "(%s and (../%s:YMD == ../%s:%s)) or "\
                                  "(../%s:YMD %s %s:YMD)" \
                    % (trigger,
                       self.prevFam[fam], fam, self.prevYMD[fam],
                       self.prevFam[fam], self.prevCond[fam], fam)
                self.ensFetchTrigger[fam] = [trigger]

                # If this experiment is calibrating its error fields against
                # its own forecasts, then wait until the early delivery 
                # forecast has reached the end of the analysis wndow
                if ip.LEDA_ERRORS_OUT and (ip.ENSCALEXPVER == ip.EXPVER):
                    hour = int(ic.only_num(fam))
                    if ip.ENSCALSTREAM == "DA":
                        fcfam = "ed%02d" % hour
                    else:
                        fcfam = "%s%02d" % (ip.ENSCALSTREAM.lower(), hour)
                    fcstep = self.period_4d - self.window_offset_4d

                    trigger = "../../main/%s/fc/model:step >= %d" \
                              % (fcfam, fcstep)
                    trigger = "(%s and (../../main/%s:YMD == ../%s:YMD))"\
                                 " or (../../main/%s:YMD > ../%s:YMD)" \
                              % (trigger, fcfam, fam,
                                 fcfam, fam)
                    self.ensFetchTrigger[fam].append(trigger)

            else:
                self.fgTrigger[fam] = None
                self.ensFetchTrigger[fam] = []

    def set_fgErrTriggers(self, allFams): # ELDA
        """ Ensemble data assimilation uses randomisation first guess
            errors, calculated in the first minimization of the control
            analysis at the previous cycle. It also uses the EDA
            background errors from the previous cycle.

            where allFams = complete list of families
        """

        self.fgErrTrigger = {}
        deltaHour = ip.EDA_PERIOD_4D

        for fam in self.famlist:
            prevTime = self.startymd[fam] - timedelta(hours=deltaHour)
            prevHour = "%02d" % (prevTime.time().hour)
            prevFam = "elda" + prevHour

            prevFamPath = "<main>/" + prevFam
            famPath = "<main>/" + fam

            # Does the previous cycle have the same date as this cycle?
            if prevFam in allFams and prevFam != fam :
                if prevTime.date() < self.startymd[fam].date():
                    condition = ">="
                    prevYMD = "YMD-1"
                else:
                    condition = ">"
                    prevYMD = "YMD"

                trigger = "%s/an/control/4dvar/uptraj_0/ifsmin == complete" %\
                    prevFamPath
                trigger += " and %s/enda_pp/ens_stats_gather == complete" %\
                    prevFamPath

                # ymd condition may be hidden on the right side of the screen
                trigger = "(%s and (%s:YMD == %s:%s)) or (%s:YMD %s %s:YMD)"\
                           % (trigger, prevFamPath, famPath, prevYMD,
                              prevFamPath, condition, famPath)

                self.fgErrTrigger[fam] = trigger
            else:
                self.fgErrTrigger[fam] = None

    def calc_eda_statistics(self, node, trigs=None, inlimit=None):
        """ calculate ensemble data assimilation statistics, where
              node    = location in suite definition tree
              trigs   = trigger for calculation
              inlimit = job limit for calculation
        """
        if not ip.LEDA_ERRORS_OUT:         
            return None

        if trigs is None:
            trigs = "fc == complete"

        with node.family("enda_pp") as fendapp:
            fendapp.add(ic.resources.joblim("enda_pp"))

            with fendapp.family("ens_stats_members") as fensstam:
                fensstam.add(Variables(SUBFSFAMILY= "")) # od
                for member in range(self.endanens + 1):
                    endafam = self.endaset[member]
                    fensstam.family(endafam[1:]).add(
                        self.sub_fs_fam(member),
                        Variables(MEMBER=  member),
                        Task("ens_stats_mem").add(
                            ic.resources.joblim("ens_stats")))

            fendapp.add(
                    Trigger(trigs),
                    InLimit(inlimit),

                    Task("ens_stats_gather").add(
                        Trigger("ens_stats_members == complete"),
                        ic.resources.joblim("ens_stats")),

                    Task("ens_cal").add(
                        Trigger("ens_stats_gather == complete"),
                        ic.resources.joblim("ens_cal")),

                    Task("ens_errors").add(
                        Trigger("ens_cal == complete"),
                        ic.resources.joblim("ens_errors")),

                    Task("ens_cal_rad"),

                    Task("ens_errors_rad").add(
                        Trigger(["ens_stats_gather", "ens_cal_rad"]),
                        ic.resources.joblim("ens_errors")))

            return "enda_pp"

    def calc_jb_statistics(self, node, inlimit=None):
        """ calculate background error statistics, where
              node    = location in suite definition tree
              inlimit = job limit for calculation
        """
        if not ip.LEDA_ERRORS_OUT:         
            return None

        with node.family("jb_stats") as fjb_stats:
            fjb_stats.add(Trigger("fc==complete"))

            with fjb_stats.family("fetch_jb_fields") as ffetchjb:
                ffetchjb.add(
                    InLimit(inlimit),
                    Variables(SUBFSFAMILY= ""),
                    ic.resources.joblim("ens_errors"),
                    Task("pre_fetch_jb_spectral"),
                    Task("pre_fetch_jb_grid"))

                for member in range(ip.N_BGMEMBERS + 1):
                    jbfam = self.jbset[member]
                    ffetchjb.family(jbfam[1:]).add(
                        Variables(MEMBER=  member,
                                  SUBFSFAMILY= jbfam),
                        Trigger(["pre_fetch_jb_spectral",
                                 "pre_fetch_jb_grid"]),
                        Task("fetch_jb_fields_mem"))

            with fjb_stats.family("jb_calc") as fjbcalc:
                fjbcalc.add(
                    Variables(SUBFSFAMILY= "/control",
                              MEMBER=      0,
                              mode=        "min",
                              ADJMIN=      "false",
                              L_CALCULATE_JBW_STATS= "true",
                              INIBEGINDATE=          ip.INIBEGINDATE,
                              INIBEGINHOUR=          ip.INIBEGINHOUR,
                              NPES_AN=     ip.NPES_AN,
                              NPOOLS=      ip.NPES_AN,
                              VAR_DELAY=   0),
                    ic.resources.joblim("an"),
                    Trigger("fetch_jb_fields == complete"))

                inc_prior = 0
                add_prior = 20

                for update in range(self.mxup_traj + 1):
                    fjbcalc.family("uptraj_%d" % update).add(
                        Task("ifsmin"),
                        Variables(uptraj= update),
                        ic.resources.priority(inc = inc_prior))
                    inc_prior = add_prior
                    add_prior = 1

            return "jb_stats"

    def err_save(self, node, trigs=None):
        if not ip.LEDA_ERRORS_OUT:
            return
        node.add(Task("eda_err_save").add(
                Event("fdb"),
                If(test= ip.REPEAT_SCOPE == "stream",
                   then= Trigger(trigs)),
                ic.resources.joblim("eda_err_save")))

    def obs_fetch_fields(self, node, fam, trig): 
        """ Fetch reference analysis for ensemble data assimilation
            calibration, where
                node        = position in suite definition tree
                fam         = name of stream/time family
                trig        = trigger for ens_fetch_fields
            return list of triggers
        """

        if (not ip.LEDA_ERRORS_OUT): #  and not ip.OD_MODE:
            return None

        tsk = node.task("ens_fetch_fields").add(
            If(ip.OD_MODE, Variables(ECF_FILES= ic.resources.home("eda"))),
            ic.resources.priority("fetch"),
            ic.resources.joblim("ens_cal"))

        fetchTrig = self.ensFetchTrigger[fam]
        if trig is not None:
            fetchTrig.append(trig)

        tsk.add(Trigger(fetchTrig))
        return tsk
        
    def fetch(self, node, member=0, mkffam=True):
        """ Fetch initial data, where:
                node     = location in suite definition tree
                member   = ensemble member
                mkffam   = True if family 'fetch' is to be defined
        """
        node.add(Variables({"STREAM": "ELDA"}))
        if mkffam:
            ffetch = node.family("fetch")
        else:
            ffetch = node

        fup = ffetch
        iniset = self.ini_fetch()
        for member in range(self.iniendanens + 1):
            mname = iniset[member]
            node = fup.family(mname)
            node.add(Variables({"SUBFSFAMILY": "/" + mname}))
            super(StreamELDA, self).fetch(node, member, False)

    def run_ref(self, node, fam, member=-1): # ELDA        
        fup = node
        memo = dict()

        if member != -1: # per-member
            return super(StreamELDA, self).run_ref(node, fam, member=member)

        for member in range(self.endanens + 1): # all-members at once
            endafam = self.endaset[member]
            node = fup.family(endafam[1:]).add(
                self.sub_fs_fam(member))
            tmp = super(StreamELDA, self).run_ref(node, fam, member=member)
            memo.update(tmp)
        return memo

    def run_an(self, node, runner, add=None, member=0, trig="", kind=None): # ELDA
        fup = node.add(add) # inlimit AN
        kinds = {  None: self.endanens,
                   "obs": self.endanensodb,
                   "ini": self.iniendanens, }

        if node.name() == "fb":
            node.add(Trigger(trig))
            trig = None

        memo = dict()

        for member in range(kinds[kind] + 1):
            endafam = self.endaset[member]
            node = fup.family(endafam[1:]).add(
                self.sub_fs_fam(member))

            tmp = super(StreamELDA, self).run_an(
                node, runner, 
                add=add,
                member=member, 
                trig=trig, kind=kind)
            memo["%s/an" % member ] = tmp        
        return memo 

    def run_fc(self, node, fclength, runner, add=None, member=0, longfc=False):
        """ Stream-dependent wrapper task for running forecast model,
            where:
                node     = location in suite definition tree
                fclength = length in hours of forecast
                runner   = method for running forecast model
                add      = parameters to add to node
                member   = ensemble member
                longfc   = True for long forecast
        """
        fup = node.add(add)
        if "fclong" in node.fullname():
            endanens = self.endanensfclong
        else:
            endanens = self.endanens

        log_trig=[]
        for member in range(endanens + 1):
            endafam = self.endaset[member]
            node = fup.family(endafam[1:])
            super(StreamELDA, self).run_fc(node, fclength, runner, 
                                           add=None, member=member,
                                           longfc=longfc)
            log_trig.append(endafam[1:])

        return log_trig

    def get_path(self, add=""):
        return add + "/control"

#======================================================================
#    Define class for Short Cut-off stream
#======================================================================

class StreamSCDA(StreamLWDA):
    """ Short cut-off analysis """

    def __init__(self):
        super(StreamSCDA, self).__init__()
        self.stream     = "scda"
        self.streamName = "SCDA"
        self.period_4d        = 6
        self.window_length_4d = 6
        # Long-window 4D-Var variables
        self.nsplit4dwin = 0
        self.lemiskf         = False
        self.lcalc_psbias    = False
        self.lcalc_rstrhbias = False
        self.fcnpes          = 192

    def active(self): # bc - SCDA
        try:
            return ip.LSCDA and not ip.ED_ONLY
        except:
            return False

    def set_famlist(self):
        self.famlist = ["bc06", "bc12", "bc18", "bc00"]

#======================================================================
#    Tune to OD
#======================================================================

#####################################################################

def marsfctask(step, fam, add=None):
    """ set of task for fc archiving """
    return (
        Variables(EMOS_TYPE= "fc"),
        ic.DefcompleteIf("bc" in fam),
        marstask("fcsfc"),
        marstask("fcml").add(
            Trigger("fcsfc:fdb or fcsfc==complete"),
            InLimit(ic.psel() + "/limits:ml")), # od-only?
        marstask("fcpl").add(
            Trigger("fcsfc:fdb or fcsfc==complete")),
        marstask("fcil").add(
            Trigger("fcpl:fdb or fcpl==complete")),
        add)

#####################################################################

def marstask(name, evt=None):
    """ define a task within local and global mars limit """
    event = None
    if evt is not None:
        event = Event(evt)
    return Task(name).add(
            ic.resources.marslimit(),
            ic.resources.marslabel(),
            event)

#####################################################################

def mars_fctrigger(fam, step, ymd_clause=None, is_eda=False): # DCDA
    """ add dependency from fc model """
    if is_eda:
        trg = ic.psel() + "/main/%s/fc eq complete" % fam
    else:
        path = ic.psel() + "/main/%s/fc/model" % fam
        trg = path + ":step gt %s" % step + " or %s==complete" % path
    if ymd_clause is None:
        trig = trg
    else:
        trig = "(%s and " % ymd_clause + trg + ")"
    return Trigger(trig)

#####################################################################

class StreamDCDA_OD(StreamLWDA):
    def __init__(self):
        super(StreamDCDA_OD, self).__init__()
        self.fclength = {} # ???
        self.fchr = {}
        self.mxup_traj = 3
        self.fcnpes          = 999
        self.length = 15

    def set_famlist(self): # dc
        """ Derive list of analysis hours for stream type """
        self.famlist = ["12dc", "00dc"] # "06dc", "18dc" needed by pop only
        # cannot be tuple while add/remove families later ...

    def set_ymds(self):
        super(StreamDCDA_OD, self).set_ymds()
        self.startYMD["06dc"] = self.startYMD["12dc"]
        self.startYMD["18dc"] = self.startYMD["12dc"]
        self.endYMD["06dc"]   = self.endYMD["12dc"]
        self.endYMD["18dc"]   = self.endYMD["12dc"]

    def set_fclengths(self):
        super(StreamDCDA_OD, self).set_fclengths()

        for fam in self.famlist:
            self.fclength[fam] = 60
            self.longfclength[fam] = 0

    def set_streamvars(self, fam):
        return (super(StreamDCDA_OD, self).set_streamvars(fam),
                Variables(EMOS_BASE= ic.only_num(fam)))

    def run_fc(self, node, fclen, runner, add=None, member=0, longfc=False):
        ffc = super(StreamDCDA_OD, self).run_fc(node, fclen, runner, 
                                                add, member, longfc)
        ffc.task("ddh").add(
            Trigger("model==complete"))

        return ffc

    def arch_fc(self, node, fam, ymd_clause): # DCDA
        """ family archive fc """

        fcsteps = { "030": { 0: "0/TO/30/BY/3",
                               3: "0/TO/30/BY/3",
                               6: "0/TO/30/BY/6" },
                  "060": { 0: "33/TO/60/BY/3",
                           3: "33/TO/60/BY/3",
                           6: "36/TO/60/BY/6"}, }

        for step, item in fcsteps.items():
            node.family("fc%s" % step).add(
                Variables(STEPS=item[0],
                             STEPS3=item[3],
                             STEPS6=item[6]),
                marsfctask(step, fam),
                mars_fctrigger(fam, step, ymd_clause, "eda" in node.fullname()),
                ic.plus6(fam))

class StreamLWDA_OD(StreamLWDA):
    """ early stage, not yet used by emos """

    def set_famlist(self):
        self.famlist = ["lw06", "lw12", "lw18", "lw00"]

    def active(self):
        return False

class StreamED_OD(StreamED):
    """ stream tuned to OD"""

    def __init__(self):
        super(StreamED_OD, self).__init__()
        self.mxup_traj = 3
        self.fcnpes = 192
        self.length = 240

    def active(self):
        return not "eda" in ic.selection()

    def set_famlist(self): # ed 
        self.famlist = ["12", "00"] 
        # 06 and 18 as fake fams, active in lag ???
        if ip.OD_MODE and ip.COMPAT:
            self.famlist = ["12", "18", "00", "06"] # COMPAT

    def set_ymds(self):
        super(StreamED_OD, self).set_ymds()
        if ip.OD_MODE and not ip.COMPAT:
          self.startYMD["06"] = self.startYMD["12"]
          self.startYMD["18"] = self.startYMD["12"]
          self.endYMD["06"]   = self.endYMD["12"]
          self.endYMD["18"]   = self.endYMD["12"]

    def set_fclengths(self):
        super(StreamED_OD, self).set_fclengths()

        for fam in self.famlist:
            self.fclength[fam] = 240
            self.longfclength[fam] = 0

        if ip.OD_MODE and not ip.COMPAT:
            self.fclength["06"] = 240
            self.fclength["18"] = 240
            self.longfclength["06"] = 0
            self.longfclength["18"] = 0
 
    def set_streamvars(self, fam): # ED
        delta_day = None
        if fam in ("00"):
            delta_day = Variables(DELTA_DAY=1,)
        if fam in ("06"):
            delta_day = Variables(LAR_4V_EF="false",
                                     LFC_DIR_FREQ="false")
        return (super(StreamED_OD, self).set_streamvars(fam),
                delta_day,
                Variables(EMOS_BASE= ic.only_num(fam),
                             REINISTREAM= "DCDA",
                             FCLENGTH= 9, # ???
                             REINITIALIZE="true",
                             USER_PRIORITY= 90),                
                )

    def run_fc(self, node, fclen, runner, add=None, member=0, longfc=False):
        ffc = super(StreamED_OD, self).run_fc(node, fclen, runner, 
                                              add, member, longfc)

        ffc.task("ddh").add(
            Trigger(["model"]))

        if "/12/" in node.fullname():
            ffc.add(
                Task("imet").add(
                    ic.resources.onws(),
                    Trigger(["ddh"]),
                    ic.resources.set_oper()),
                    
                Task("ddh_arm").add(
                    ic.resources.onws(),
                    Trigger(["ddh"]),
                    ic.resources.set_oper()))

        return ffc

    def arch_fc(self, node, fam, ymd_clause): # ED - DA
        """ family archive fc """

        if fam in ("06", "18"):
            fcsteps = { "030": { 0: "0/TO/30/BY/3",
                               3: "0/TO/30/BY/3",
                               6: "0/TO/30/BY/6" },
                      "060": { 0: "33/TO/60/BY/3",
                               3: "33/TO/60/BY/3",
                               6: "36/TO/60/BY/6"},
                      }
            wvsteps = {}

        elif fam in ("12", "00"):
            fcsteps = { "018": { 0: "0/TO/18/BY/1",
                               3: "0/TO/18/BY/3",
                               6:"0/TO/18/BY/6"},
                      "036": { 0: "19/TO/36/BY/1",
                               3: "21/TO/36/BY/3",
                               6: "24/TO/36/BY/6"},
                      "054": { 0: "37/TO/54/BY/1",
                               3: "39/TO/54/BY/3",
                               6: "42/TO/54/BY/6"},
                      "072": { 0: "55/TO/72/BY/1",
                               3: "57/TO/72/BY/3",
                               6: "60/TO/72/BY/6"},
                      "090": { 0: "73/TO/90/BY/1",
                               3: "75/TO/90/BY/3",
                               6: "78/TO/90/BY/6"}
                      }     
            wvsteps = { "030": { 0: "0/TO/30/BY/1",
                                 'spectral': "1/TO/30/BY/1", },
                        "060": { 0: "31/TO/60/BY/1",
                                 'spectral': "31/TO/60/BY/1", },
                        "090": { 0: "61/TO/90/BY/1",
                                 'spectral': "61/TO/90/BY/1", },
                      "144": { 0: "93/TO/144/BY/3",
                               'spectral': "93/TO/144/BY/3", },
                        "240": { 0: "150/TO/240/BY/6",
                                 "spectral": "150/TO/240/BY/6" }}

            import satim # !!! limit satim_ret needed
            fsatim = satim.Satim().call_satim_lag(ymd_clause, fam)
            node.up().add_family(fsatim)

        else: 
            fcsteps = {}
            wvsteps = {}

        for step, item in fcsteps.items():
              node.family("fc%s" % step).add(
                  Variables(STEPS=item[0],
                               STEPS3=item[3],
                               STEPS6=item[6],),
                  If(test= fam not in ("06", "18"), 
                     then= Variables(FCLENGTH=self.fclength[fam])),
                  marsfctask(step, fam),
                  mars_fctrigger(fam, step, ymd_clause, "eda" in node.fullname()))

        for step, item in wvsteps.items():
            node.family("wv%s" % step).add(
                Trigger("(%s and " % ymd_clause + ic.psel() + 
                           "/main/%s/fc/model==complete)" % fam),
                marstask("fc12g").add(
                    Variables(STEPS= item[0],
                                 STEPS_SPECTRAL= item["spectral"])))

class StreamELDA_OD(StreamELDA):
    """ stream tuned to OD """

    def __init__(self):
        super(StreamELDA_OD, self).__init__()
        self.endanens       = 10
        self.iniendanens    = 10
        self.endanensodb    = 10
        self.endanensfclong = 0 
        self.mxup_traj       = 2
        self.lcalc_psbias    = ip.LCALC_PSBIAS
        self.lcalc_rstrhbias = False # ip.LCALC_RSTRHBIAS
        self.fcnpes          = 999
        self.length = 15

    def _eda_families(self):
        """ Derive the lists of EDA families """

        self.endaset = ["/control"]
        for member in range(1, ip.ENDANENS + 1):
            self.endaset.append(MEMBER + "%02d" % member)

        self.endaodbset = ["/control"]
        for member in range(1, ip.ENDANENSODB + 1):
            self.endaodbset.append("/enda%02d" % member)

        self.jbset = ["/jb_control"]
        for member in range(1, ip.N_BGMEMBERS + 1):
            self.jbset.append("/jb_enda%02d" % member)

    def set_famlist(self): # elda
        if "eda" in ic.selection():
            self.famlist = ["12", "00"]
        else:
            self.famlist = ["elda12", "elda00", "elda06", "elda18"]

    def active(self):
        return "eda" in ic.selection()

    def set_fclengths(self):
        super(StreamELDA_OD, self).set_fclengths()

        for fam in self.famlist:
            self.fclength[fam] = 15
            self.longfclength[fam] = 0

    def set_streamvars(self, fam):
        return (super(StreamELDA_OD, self).set_streamvars(fam),
                Variables(EMOS_BASE= ic.only_num(fam),
                          FCLENGTH= self.fclength[fam]))

    def arch_fc(self, node, fam, ymd_clause): # ELDA
        node.family("fc015").add(
            Variables(STEPS= "3/6/9/12/15",
                      STEPS3= "3/6/9/12/15",
                      STEPS6= "6/12"),
            ic.plus6(fam),
            marsfctask("015", fam, 
                       add=Variables(FCLENGTH= self.fclength[fam])),
            mars_fctrigger(fam, "15", ymd_clause, "eda" in node.fullname()))

        node.add(
            marstask("fc12g").add(
                Trigger("(%s and " % ymd_clause + ic.psel() +
                           "/main/%s/fc==complete)" % fam),
                Variables(STEPS= "0/TO/15/BY/3",
                          STEPS_SPECTRAL= "3/TO/15/BY/3"),
                ic.plus6(fam)))

class StreamSCDA_OD(StreamSCDA):
    """ stream tuned to OD """

    def __init__(self):
        super(StreamSCDA_OD, self).__init__()
        self.mxup_traj = 3
        self.length = 90
        self.fcnpes = 384

    def set_famlist(self): # scda
        self.famlist = ["06bc", "12bc", "18bc", "00bc"]

    def set_fclengths(self):
        super(StreamSCDA_OD, self).set_fclengths()

        for fam in self.famlist:
            self.fclength[fam] = 90
            self.longfclength[fam] = 0

    def set_streamvars(self, fam):
        delta_day = None
        if fam in ("06bc", "00bc", "bc00", "bc06"):
            delta_day = Variables(DELTA_DAY=1)
        return (super(StreamSCDA_OD, self).set_streamvars(fam),
                delta_day,
                Variables(EMOS_BASE= ic.only_num(fam),
                             EMOS_STREAM= self.streamName,
                             INISTREAM="DA",
                             PARALLEL=4,
                             REINIPERIOD_4D= 6,
                             REINISTREAM= "DA",
                             REINITIALIZE= "false"),
                ic.resources.account("/bc/"))

    def arch_fc(self, node, fam, ymd_clause): # SCDA
        """ family archive fc """

        fcsteps = { "018": { 0: "0/TO/18/BY/1",
                               3: "0/TO/18/BY/3",
                               6:"0/TO/18/BY/6"},
                    "036": { 0: "19/TO/36/BY/1",
                             3: "21/TO/36/BY/3",
                             6: "24/TO/36/BY/6"},
                    "054": { 0: "37/TO/54/BY/1",
                             3: "39/TO/54/BY/3",
                             6: "42/TO/54/BY/6"},
                    "072": { 0: "55/TO/72/BY/1",
                             3: "57/TO/72/BY/3",
                             6: "60/TO/72/BY/6"},
                    "090": { 0: "73/TO/90/BY/1",
                             3: "75/TO/90/BY/3",
                             6: "78/TO/90/BY/6"}
                    }     

        for step, item in fcsteps.items():
              node.family("fc%s" % step).add(
                  Variables(STEPS=item[0],
                               STEPS3=item[3],
                               STEPS6=item[6], ),
                  ic.DefcompleteIf(fam in ("06", "18")),
                  If(test= fam in ("06", "18"),
                     then= ic.plus6(fam)),
                  marsfctask(step, fam),
                  mars_fctrigger(fam, step, ymd_clause, True))

        wvsteps = { "030": { 0: "0/TO/30/BY/1",
                                 'spectral': "1/TO/30/BY/1", },
                      "060": { 0: "31/TO/60/BY/1",
                               'spectral': "31/TO/60/BY/1", },
                      "090": { 0: "61/TO/90/BY/1",
                               'spectral': "61/TO/90/BY/1", },}
            
        for step, item in wvsteps.items():
                node.family("wv%s" % step).add(
                    Trigger("(%s and " % ymd_clause + ic.psel() + 
                            "/main/%s/fc/model==complete)" % fam),
                    marstask("fc12g").add(
                        ic.DefcompleteIf(fam in ("06", "18")),
                        Variables(STEPS= item[0],
                              STEPS_SPECTRAL= item["spectral"])))

#======================================================================
#    Define stream control class
#======================================================================
STREAMS = [StreamLWDA(), StreamED(), StreamELDA(), StreamSCDA()]

class StreamControl(object):
    """ Construct the stream-dependent control structures needed for a
        RD data assimilation experiment """

    def __init__(self):

        self.streamClassList = []
        allFams = []

        for streamClass in STREAMS:

            if not streamClass.active():
                continue

            # print "appending", streamClass, type(streamClass)
            self.streamClassList.append(streamClass)

            # For each stream type, find the list of hours at which
            # the analysis is run
            streamClass.set_famlist()
            allFams.extend(streamClass.famlist)

            # For each stream type and analysis hour, find the 
            # YMD repeat limits
            streamClass.set_ymds()

            # For each stream type and analysis hour, find the 
            # length in hours of the forecast
            streamClass.set_fclengths()

        # Before calculating triggers which may be across different streams,
        # we must generate allFams[], the list of all possible stream/hour 
        # combinations. This is to avoid generating triggers to non-existent
        # stream/hour families. 
        for streamClass in self.streamClassList:

            # For each stream type and analysis hour, find the first guess 
            # trigger for the main family.
            # Delayed cut-off and early-delivery analyses wait for the
            # previous delayed cut-off cycle's forecast to complete.
            # The ensemble data assimilation waits for its own previous cycle
            # to complete.

            streamClass.set_fgParams()
            streamClass.set_prevParams(allFams)
            streamClass.set_fgTriggers()

            # For each stream type and analysis hour, find the first guess 
            # error trigger for the main family (if one is needed)
            streamClass.set_fgErrTriggers(allFams)
