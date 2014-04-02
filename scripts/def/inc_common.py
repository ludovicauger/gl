#!/usr/bin/env python
""" A module to provide a suite skeleton + resource class """

import ecf #  as ecflow
import parameters as ip
from ecf import Suite, Family, Task, Variables, Trigger, \
    Meter, Label, Event, Time, Date, Late, InLimit, If, \
    Defs, Client
from ecf import COMPLETE, ACTIVE, ABORTED, SUBMITTED, QUEUED, UNKNOWN, \
    Defcomplete, DefcompleteIf, Limit, Task, Family, \
    Complete, TriggerImpossible, TriggerAlways, Repeat
import unittest, popen2, os, pwd

############################
#                          #
# Define module methods    #
#                          #
############################

LINUXCL = "lxab"

def only_num(seq):
    """ useful to extract digits from family name, 00bc.bc00 ..."""
    return filter(type(seq).isdigit, seq)[-2:]

def true(condition):
    """ useful to define a server-variable 'true' or 'false'"""
    if condition:
        return 'true'
    return 'false'

def version():
    """ global version """
    return ip.VERSION

def cycle():
    """ global version """
    return ip.CYCLE

def selection():
    """ global selection"""
    return ip.SELECTION

def psel():
    """ selection as a path"""
    return "/%s" % selection()

################################################################################

def plus6(fam, one=True):
    """ well..."""

    def calc_h_delta(hour, one=True):
        """ common function for plus6 and minus6 """
        delta = 0
        if hour < 0:
            hour = 18
            delta = -1
        shh = "%02d" % hour
        familym6 = shh
        var = Variables(EMOS_BASE= shh)
        if delta: 
            var.next_ = Variables(DELTA_DAY= delta)
        if one: 
            return var
        return var, familym6

    hour = int(only_num(fam))
    hp6  = int(hour) + 6
    return calc_h_delta(hp6, one)

############################
#                          #
# Define Resources class   #
#                          #
############################

def joblim(npes, threads, cputime, condition=True):
    """ factorisation """ # mem priority ???
    if not condition: return None
    if npes < 1:
        if threads < 1:
            return Variables(CPUTIME=  cputime)
        else:
            return Variables(THREADS= threads,
                             CPUTIME=  cputime)
    return Variables(NPES=     npes,
                     THREADS=  threads,
                     CPUTIME=  cputime)
              
class Resources(object):
    """ Resources-related data and methods """

    def __init__(self):
        self.prio_name = "PRIORITY" # emos uses another name

        self.priorities = { "fast":  ip.NORMAL_PRIORITY + 1,
                            "fetch": ip.NORMAL_PRIORITY - 10,
                            "store": ip.NORMAL_PRIORITY - 10 }

        self.joblims =         {
            "sync_rstrhbias": None,
            "enda_pp" : None,
            "eda_err_save": None,
            "archive_odb": None,
            "archive_prepare": {   "NPES":     ip.NPES_MKCMA,
                                   "THREADS":  1,
                                   "CPUTIME":  ip.CPUTIME_MKCMA, },
            "pre1crad_iasi": None,
            "obstat_archive": {"CPUTIME": 1000},
            "obstat_merge": { "NPES":     1,
                              "THREADS":  ip.THREADS_MKCMA,
                              "CPUTIME": 200, },
            "an": #   """ Resources for parallel analysis jobs """
            {   "NPES":     "%NPES_AN%",
                "THREADS":  ip.THREADS_AN,
                "CPUTIME":  ip.CPUTIME_AN,
                "NPES_CCMA": "%NPOOLS%"},

            "cma": #        """ Resources for parallel observation jobs """
            {"NPES":     ip.NPES_MKCMA,
             "THREADS":  ip.THREADS_MKCMA,
             "CPUTIME":  ip.CPUTIME_MKCMA},

            "fc": #        """ Resources for parallel forecast jobs """
            { "NPES":     ip.NPES_FC,
              "THREADS":  ip.THREADS_FC,
              "CPUTIME":  ip.CPUTIME_FC},

            "fclong":#         """ Resources for long forecast jobs """
            { "NPES":     ip.NPES_FC_LONG,
              "THREADS":  ip.THREADS_FC,
              "CPUTIME":  ip.CPUTIME_FC_LONG},            

            "lowres": #        """ Resources for parallel lowres jobs """
            {"NPES":     ip.NPES_LRS,
             "THREADS":  ip.THREADS_LRS,
             "CPUTIME":  ip.CPUTIME_LRS},

            "persSST": #         """ Resources for parallel getpersSST jobs """
            {"NPES":     4,
             "THREADS":  2,
             "CPUTIME":  ip.CPUTIME_INI},
        
            "sst": #         """ Resources for parallel sea surface temp analysis jobs """
            {"NPES":     ip.NPES_SST,
             "THREADS":  ip.THREADS_SST,
             "CPUTIME":  ip.CPUTIME_SST},

            "snow": #         """ Resources for parallel snow analysis jobs """
            {"NPES":     ip.NPES_SNOW,
             "THREADS":  ip.THREADS_SNOW,
             "CPUTIME":  ip.CPUTIME_SNOW},

            "ens_stats": #         """ Resources for parallel EDA stats jobs """
            {"NPES":     1,
             "THREADS":  16,
             "CPUTIME":  ip.CPUTIME_AN},

            "ens_errors": #         """ Resources for parallel EDA error jobs """
            {"NPES":     1,
             "THREADS":  2,
             "CPUTIME":  ip.CPUTIME_AN},

            "ens_cal": #         """ Resources for parallel EDA calibration jobs """
            {"NPES":     24,
             "THREADS":  1,
             "CPUTIME":  ip.CPUTIME_AN},

            "wavini": {"MEM":      ip.MEM_BIG_SERIAL,
                       "CPUTIME":  200},
            }

        if ip.DO_INTER:
            self.joblims["ini"] = {
                "NPES":     ip.NPES_INI,
                "THREADS":  ip.THREADS_INI,
                "CPUTIME":  ip.CPUTIME_INI,
                "QUEUE":    "parallel"}
        else:
            self.joblims["ini"] = {
                "NPES":     1,
                "THREADS":  1,
                "CPUTIME":  100,
                "QUEUE":    "normal"}
                
    def setup(self, kwarg):
        pass

    def joblim(self, name):
        return Variables(self.joblims[name])

    def priority(self, name=None, inc=0):
        if name is None:
            prio = ip.NORMAL_PRIORITY + inc
        else:
            prio = self.priorities[name] + inc
        return Variables({self.prio_name: prio})
                
    def onws(self, host=None):
        """ Resources for workstation jobs """
    
        return Variables({"ECF_JOB_CMD":  'ecfsubmit_v3 %ECF_JOB% %WSHOST% %USER%',
                          "ECF_KILL_CMD": 'ecfkill_v3 %ECF_JOB%',
                          "QUEUE":        ip.WSQUEUE,
                          "LOGDIR":       resources.home(), # ip.ECF_HOME, #
                          })

    def onsc(self, host=None):
        """ Resources for super-computer jobs """
    
        return Variables({"ECF_JOB_CMD":  'ecfsubmit_v3 %ECF_JOB% %SCHOST% %USER%',
                          "ECF_KILL_CMD": 'ecfkill_v3 %ECF_JOB%',
                          "LOGDIR":       ip.LOGROOT, })

    def onsc_bk(self, host=None):
        return Defcomplete() # does RD need ability to run on bk

    def account(self, node): 
        return None # used by emos

    def home(self, add=""): 
        # if add != "" : 
        #     return ip.ECF_HOME + "/" + add
        # return ip.ECF_HOME # may not be used by rd, NOT used by emos
        if add != "" : 
            return os.getenv("ECF_HOME", "/tmp/%s" % ip.USER)
        return os.getenv("ECF_HOME", "/tmp/%s" % ip.USER)
    def set_oper(self): 
        return None  # used by emos
    def is_oper(self):  
        return False # used by emos
    def user(self): 
        return os.getlogin()
    def marslabel(self): 
        return None
    def marslimit(self): 
        return None

#======================================================================
#    Define Seed class
#======================================================================

class Seed(object):
    """ A class for suite skeleton """

    def __init__(self, defs=None, stype="an"):
        """ constructor method, where:
                defs  = ecflow suite definition
                stype = suite type
        """

        if type(defs) == str: 
            raise BaseException()
        super(Seed, self).__init__()
        self.cdp = ip.CDP # "/usr/local/apps/sms/bin/cdp "
        self.ecf = ip.ECF # "/usr/local/apps/ecflow/current/bin/ecflow_client "
        self.client = None

        # kind = "debug"
        # kind = "release"
        # self.ecf = "/var/tmp/map/work/p4/merlin/workspace/"
        # self.ecf += "MyProject/Client/bin/gcc-4.5/%s/ecflow_client" % kind
        self.extern_nodes = []
        self.browser = '${BROWSER:=firefox} -remote "openURL(%URLBASE%/%URL%)"'

        if defs == None: 
            self.defs = ecf.Defs()
        else: 
            self.defs = defs
        self.limits_d = dict()
        ecf.ECF_MODE = "ecflow"

    def _setenv(self, user, home=None):
        """ set additional variables """

        if user == "emos": 
            pass
        else:
            user = pwd.getpwuid(os.getuid())[0]
            if user[:1] == "m": 
                group = "ma"
            elif user[:1] == "r": 
                group = "rd"
            else: 
                print "hum..."
                raise BaseException()
            if home is not None:
                ecf_home = home
                sclogdir = home
            else:
                ecf_home = "/scratch/%s/%s/output" % (group, user)
                ecf_home = "/tmp/%s/ecf" % (user)
                sclogdir = ecf_home
            return ecf_home, sclogdir

    def _load_extern(self):
        """ another interface to define extern at once """

        if type(self.defs) == str: 
            raise
        for i in self.extern_nodes:
            self.defs.add_extern(i)

    def _extern(self):
        """ create self variable for externs and loads them """
        self.extern_nodes += [
            "/limits:mars",
            "/limits:hpc",
            "/limits:lcl",
            "/limits:linux_cluster",
            "/limits:lxab",
            "/limits:swarm",
            "/limits:ha_pp",
            "/limits:ecfs",
            "/limits:obs_get",
            "/limits:pdb",
            "/limits:q2diss",
            "/limits:pdb_bc",
            "/limits:q2diss_bc",
            "/limits:rebuild" ]

    def suite(self):
        """ create suite """
        with self.defs.suite(ip.OWNER) as node:
            node.defstatus("suspended")
            with node.family(ip.EXPVER) as fexpver:
                self.limits(fexpver)
                self.setup(fexpver)
                with fexpver.family(stype) as fstype:
                    self.make(fstype)
                    self.obs(fstype)
                    self.main(fstype)
                    self.lag(fstype)            
                    self.wsjobs(fstype)            
                    self.endFamily(fstype)
                self.finalize(fexpver)
        return node

    def setup(self, node):
        """ define variables (empty) """
        pass

    def limits(self, node):
        """ define limits (empty) """
        pass

    def make(self, node):
        """ define variables (empty) """
        pass

    def obs(self, node):
        """ define variables (empty) """
        pass

    def main(self, node):
        """ define main (empty) """
        return node

    def lag(self, node):
        """ define lag (empty) """
        pass

    def wsjobs(self, node):
        """ define wsjobs (empty) """
        pass

    def endFamily(self, node):
        """ final steps of an family (empty) """
        pass

    def finalize(self, node):
        """ clean up after experiment (empty) """
        pass

    def display(self):
        """ print defs """
        ecf.ecflow.PrintStyle.set_style(ecf.ecflow.Style.DEFS)
        print self.defs

    def expand(self, filename):
        """ dump the definition into a file """
        if self.defs == None: 
            return
        fop = open(filename, "w")
        ecf.ecflow.PrintStyle.set_style(ecf.ecflow.Style.DEFS)

        # print (self.defs, file=fop)
        print >> fop, self.defs

    def command(self, nick=None, host="localhost", 
		port=314159, cmd="echo",
                name=None, passwd="1"):
        """ issue command to sms server """
        os.getlogin = lambda: pwd.getpwuid(os.getuid())[0]
        if name == None: 
            name = os.getlogin()
        log = ""
        if host != None: 
            nick = host
            log += "set SMS_PROG %s\n" % port

        if host == "" or port == "" or nick == "":
            log = ""
        else:
            log += "login %s %s %s\n" % (nick, name, passwd)
        run = "%s" % self.cdp + " <<EOF\n" + log + cmd + "\nexit 1-$rc\nEOF"

        print "###cmd:###", run
        rtc = os.system(run)
        if rtc == 0: # 0 is error for cdp
            print rtc
            raise BaseException()

    def get(self, nick=None, host="localhost", port=314159, 
            suite=None, name=None, passwd="1", filename=None):
        """ get/show a suite from sms server """
        if filename == None: 
            filename = suite
        pos = filename.rfind('/')
        if pos > 0:
            filename = filename[pos+1:]            

        get  = "get  /%s\n" % suite
        show = "show /%s > %s.tmp\n" % (suite, filename)

        get  = "status > /dev/null;\n"
        show = "ls -NRVv /%s | sort " % selection() + " > %s.tmp\n" % filename
        self.command(nick, host, port, get + show, name, passwd)
        filename += ".tmp"
        grep  = "grep -E -v '(alias|FREE|/06/archive/fc|/06/archive/obs|/06/archive/archive_odb|/18/archive/fc|/18/archive/obs|/18/archive/archive_odb|/sync/sc:|satim:SMS|lag/12bc:|lag/00bc:|SMSKILL|SMSSTATUS|SMSCMD|SMSURL|:URL|ablamor|localhost|/home/ma/emos)'"

        if "macc" in selection():
            grep += "| grep -v /verif "

        cmd = "%s %s > xxx; mv xxx %s" % (grep, filename, filename)
        print cmd
        os.system(cmd)

    def play(self, nick=None, host="localhost", port=314159, path=None,
             name=None, passwd="1", filename=None):
        """ play a suite into sms server """
        if filename == None:
            filename = selection() # ??? 
        if path == None:
            path = psel()
        pos = filename.rfind('/')
        if pos > 0:
            filename = filename[pos+1:]            

        filename += ".exp"
        self.expand(filename)
        play = "play -r %s %s\n" % (path, filename)
        self.command(nick, host, port, play, name, passwd)

    def playl(self, path=None, filename=None):
        """ play a suite into sms server """
        if filename == None:
            filename = selection() # ??? 
        if path == None:
            path = psel()
        pos = filename.rfind('/')
        if pos > 0:
            filename = filename[pos+1:]            

        filename += ".exp"
        self.expand(filename)
        play = "play -l %s %s\n" % (path, filename)
        self.command("", "", "", play, "", "")

    def load(self, host="localhost", port=3141, filename=None, path=None):
        """ load a suite into ecflow server """
        if path == None:
            path = selection()
        if filename == None: 
            filename = "/tmp/%s.exp" % selection() # ???
        if host == None: 
            host = "localhost"
        if self.client == None: 
            self._login(host=host, port=port)

        clt = ecf.Client(host, port)

        self.expand(filename)
        # cmd = self.ecf + " --port %s --host %s " % (port, host)
        # pos = filename.rfind('/')
        # if pos > 0: filename = filename[pos+1:]
        self.expand(filename + ".exp")
        output = ""
        try:
            # ping = cmd + "--ping";             os.system(ping)
            clt.ping()
        except:
            print "no server found"
            raise BaseException()

        try:
            suites = clt.suites()
            # out, err = popen2.popen2(suites)
            # output = out.readlines()
        except RuntimeError, err:
            print "#except#", output, "#", err
            output = "No suites"
            raise BaseException()

        print path, host, port, filename
        if 1: # try:
            # clt.replace(path, filename + ".exp", True, True)
            clt.replace(path, self.defs)

        else: # except:
            # if output == "No suites":
            # cmd += "--load %s.exp" % filename
            # clt.load(filename + ".exp")
            clt.load(self.defs)
            # cmd += "--replace %s %s.exp false force" % (path, filename)

    def _login(self, host="localhost", uid=None, passwd=None, port=None):
        """ login to sms server """
        if host == None: 
            host = "localhost"
        if uid  == None: 
            os.getlogin = lambda: pwd.getpwuid(os.getuid())[0]
            uid  = os.getlogin()
        if passwd == None: 
            passwd = "1"
        if port == None: 
            port = 31415
        elif port < 65535: # ecflow
            self.client = ecf.Client()
            self.client.set_host_port(host, port)
            return self.client


def logfiles(famlist, kind, lfs=True, host="localhost", add=None):
    """ define logtask+logfilestore """
    if famlist is None: 
        raise BaseException # return
    if type(famlist) is not tuple and type(famlist) is not list:
        print "famlist shall be a list: ", famlist, type(famlist)
        raise BaseException()
    tls = None
    tlf = Task("logfiles").add(
            resources.onws(),
            Variables(LOGTASK=kind,
                      ECF_FILES= resources.home(),
                      WSHOST=host,
                      SCHOST=host),)
    if lfs:
        # famlist = list(famlist).append("logfilestore")
        tlf.add(Late("-s +00:05 -c +00:15"),
                Variables(MOVE_TO_ECFS= "no"))
        tls = Task("logfilestore").add(
                resources.onws(),
                Variables(KEEPLOGS= "no",
                          WSHOST= LINUXCL, # host, 
                          SCHOST= LINUXCL, # host
                          LOGSTOECFS= "no",
                          MOVE_TO_ECFS= "yes",
                          LOGTASK= kind,
                          ECF_FILES= resources.home(), ))
    else:
        tlf.add(Variables(MOVE_TO_ECFS= "yes"))
    if add is not None: tlf.add(add)
    tlf.add(Trigger(famlist))
    return (tls, tlf)

class ResourcesEMOS(Resources):
    """ derive resources from RD"""

    def __init__(self):
        super(ResourcesEMOS, self).__init__()
        self.configurable = dict()

    def setup(self, kwargs):
        for key, val in kwargs.items():
            self.configurable[key] = val

    def set_oper(self):
        """ set complete when node oper """
        return self.configurable["set_oper"]()     # return set_oper()

    def home(self, add=""): 
        try:
            return self.configurable["home"](add)
        except: 
            return super(ResourcesEMOS, self).home(add)

    def account(self, node): 
        try:
            return self.configurable["account"](node)
        except:
            return None

    def is_oper(self): 
        return self.configurable["is_oper"]()

    def onws(self, host=None): 
        try:
            return self.configurable["onws"](host)
        except: 
            return super(ResourcesEMOS, self).onws(host)

    def onsc(self, host=None): 
        try:
            if host is None: host = ip.SCHOST
            return self.configurable["onsc"](host)
        except: 
            return super(ResourcesEMOS, self).onsc(host)

    def onsc_bk(self, host=None): 
        return self.configurable["onsc_bk"](host)

    def joblim(self, name):
        joblims = { "pre1crad_iasi": Variables(CPUTIME=1500,
                                             MAXTASK=16),
                  "ini": joblim(1, 1, 200),

                    "an": #   """ Resources for parallel analysis jobs """
                      (joblim("%NPES_AN%", 16, 40000)),

                  "cma": (joblim(8, 1, 2500),
                          # Variables(NPES_ECMA= "%ANNPES%",
                          #          NPOOLS_ECMA= "%ANNPES%")
                          ),
                  "enda_pp": (Variables(# SUBFSFAMILY= "",
                                        ECF_FILES= resources.home("eda")),
                              joblim(1, 1, 12000)), # emos can store any attributes
                  "ens_stats_mem": joblim(1, 16, 12000),
                  "eda_err_save": Variables(EMOS_TYPE= "undef",
                                            FSFAMILY= "an",
                                            ECF_FILES= resources.home("archive")),
                  "archive_odb": (joblim(1, 1, 2000),
                                  Variables(ALLSKY_OBSGRP= -1, FSFAMILY= "an",),
                                  Task("archive_surf_conv"),
                                  Task("archive_ralt"),),
                  "archive_prepare": Variables(ALLSKY_OBSGRP=-1,
                                               NPES=1,
                                               THREADS=1,
                                               ECF_FILES=resources.home("smsfiles")),

                  "fc": (joblim("%FCNPES%", 8, 120000),
                         Variables(USER_PRIORITY= 94,),
                         # resources.account("model"), not for eda
                         If(test= "eda" in psel(), 
                            then= Variables(THREADS=4))),
                  "fclong": (joblim("%FCNPES%", 8, 12000), # same as fc at the moment
                             Variables(USER_PRIORITY= 94,),
                             resources.account("model")),
                    
                  "obstat_merge": (Variables(PRIORITY= 51,THREADS=1, NPES=1, CPUTIME= 700),
                                   If(test= "eda" in psel(),
                                      then= Variables(ECF_FILES= resources.home("fb")))),
                  "sync_rstrhbias": Variables(ECF_FILES= resources.home("smsfiles")), 
                  "obstat_archive": joblim(1, 1, 1000),
                    "wavini": None, # ??? OK for make
                    "ens_errors": None, # ??? 
                    "ens_cal": (Variables(CPUTIME=12000,
                                          THREADS= 1,
                                          NPES= 24)),
                  }
                    
        if "eda" in selection():
            joblims["an"] = (joblim("%NPES_AN%", 8, 40000))

        try:
            return joblims[name]
        except KeyError:
            return super(ResourcesEMOS, self).joblim(name) # RD return dict for variables

    def priority(self, name=None, inc=0):
        if name == "fetch": 
            return None # so special priority for emos fetching data
        if name == "store": 
            return None # so special priority for emos fetching data
        return super(ResourcesEMOS, self).priority(name, inc)

    def marslimit(self):
        """ add internal - external limit """
        return (InLimit("/%s/limits:mars" % selection()), # ???
                InLimit("/limits:mars"))

    def marslabel(self):
        """ add labels + event for mars"""
        return (Label("files", ""), Label("info",  ""), Event("fdb"))

#############################################################
"""
EOF          abort        action       autocancel   automigrate  autorestore  
clock        complete     cron         date         day          defstatus    
edit         endfamily    endsuite     endtask      event        extern       
family       inlimit      label        late         limit        meter        
owner        repeat       suite        task         text         time         
today        trigger      

defined in a tree/tuple/dictionnary structure:
key may be 
  a family or a task (default) dictinguished by subkey 'type'
  attributes names are then reserved words 'limit', 'event', 'meter', 'label' ...
"""


def expand_dict(node, dct):
    """ expand a dictionary to task-attributes """
    for key in dct:
        tsk = node.task(key)
        if dct[key] is None: 
            continue
        if "t" in dct[key]:
            tsk.add(Trigger(dct[key]["t"]))
        if "trigger" in dct[key]:
            tsk.add(Trigger(dct[key]["trigger"]))

        if "d" in dct[key]:
            tsk.add(Date(dct[key]["d"]))
        elif "date" in dct[key]:
            tsk.add(Date(dct[key]["date"]))

        if "l" in dct[key]:
            tsk.add(Late(dct[key]["l"]))
        elif "late" in dct[key]:
            tsk.add(Late(dct[key]["late"]))

        if "defcomplete" in dct[key]:
            if dct[key]["defcomplete"]:
                tsk.add(Defcomplete())
            if "defstatus" in dct[key]:
                tsk.add_defstatus(dct[k]["defstatus"])
    return node

class Expanded(Seed):
    def main(self, node):
        tree = {
            "limit":  { "type": "limit", "size": 10},
            "limit2": { "type": "limit", "size": 5},

            "fam": { "type": "family",
                     "t1": "task",
                     "f2": "family", },
            "t2": { "type": "task", # default is task anyway                    
                    "meter" : {"type": "meter", 
                               "kind": "enumerated", 
                               "content": ["a", "b", "c", "d", "e", "f"] },
                    "autocancel": True, },
            "t3": { "event": "1",
                    "ev" : {"type": "event", },
                    "step": { "type": "meter",
                               "init": 1,
                               "stop": 10,
                               "step": 2, },
                    "label": { "name": "info",
                               "default": "" },
                    "time": "00:00 23:59 00:10",
                    "date": "*.*.1", },
            "t4": { "cron": "00:00 23:59 00:10", },
            "t5": { "day": "monday", 
                    "meter" : {"type": "meter", 
                               "kind": "string", 
                               "content": ["a", "b", "c", "d", "e", "f"] }
                    },
            "t6": { "defstatus": "complete", 
                    "today": "10:00 11:00 00:15",
                    "YMD": { "type": "meter",
                             "kind": "date",
                             "init": 20010101,
                             "stop": 20011231,
                             "step": 2, },
                    },
            "t7": { "edit": { "variable": "value", "v2": "v2" }, 
                    "late": "-s 00:02 -a +00:10 -c +01:00",
                    "trigger": "t6 eq complete",
                    "complete": "t3:1",
                    "inlimit": "limit", }                    
            }
        expand_dict(node, tree)

        return node

class TestExpand(unittest.TestCase):
    """ unit test"""
    def test_expand(self):
        import cli_proc
        ip.SELECTION = "expand"
        ip.EXPVER = "9001"
        suites = {"expand": Expanded(), }
        # argv = 
        cli_proc.process(suites, compare=False)


def pmain():
    """ facilitate trigger writing"""
    return psel() + "/main"
def plag():
    """ facilitate trigger writing"""
    return psel() + "/lag"

def fam_from_node(node):
    """ fam in found beyond /main"""
    path = node.fullname()
    start = path.find("main/")
    stop = path[start+5:].find("/")
    if stop > 0:
        return path[start+5:start+5+stop]
    return path[start+5:]

def add_ymds(node, fam, sub="/lag"):
    """ a function to deal with the fact that multiple places need
    triggers (/X/Y:YMD gt /X/Z:YMD) or (/X/Y:YMD eq /X/Z:YMD and
    <path> eq complete)"""
    kind = ip.REPEAT_SCOPE
    path = node.get_abs_node_path()
    pos = path.find(sub)
    main = path[:pos] + "/main"

    if kind != "stream":
        main += "/%s" % fam
        subp  = main.replace("/main", sub)
        add_ymd = "and %s:YMD == %s:YMD or " % (main, subp) + \
                "(%s:YMD gt %s:YMD)" % (main, subp)
    else:
        subp  = main.replace("/main", sub)
        main += "/%s" % fam
        subp += "/%s" % fam
        add_ymd = "and %s:YMD == %s:YMD or " % (main, subp) + \
            "(%s:YMD gt %s:YMD)" % (main, subp)
    return main, subp, add_ymd

def fdb_arch_task(name, triggers=None, fdb=None, mem=0, add=True):
    """ add task with event fdb, variable MEM, 
        register to trigger list triggers, and eventually 
        add trigger to previous task fdb event

        task [name]
        event fdb
        edit MEM [mem]
        trigger [previous_task]:fdb
        # name is added to the trigger list [triggers]
                  
    """
    if not add:
        return None
    tsk = Task(name).add(
                         Event("fdb"),
                         If(test= mem>0,
                         then= (Variables(MEM=mem))))
    if triggers is not None:
        triggers.add(name)
    if fdb is not None:
        fdb.add(tsk)
    return tsk
      
class FdbTrigger(object):
    """ a class to add a trigger on previous task fdb event """
    def __init__(self):
        self.prev = None

    def add(self, node):
        """ add trigger when called more than once,
            and remember the name of the previous node """
        if self.prev != None:
            node.trigger("%s:fdb" % self.prev)
        self.prev = node.name()

class MemoTrigger(object):
    """ a class to collect list of node names to expect completed """
    def __init__(self):
        self.list = []
        self.prev = FdbTrigger()

    def add(self, node):
        """ add another name (string) or node (task, family) """
        if type(node) == str:
            self.list.append(node)
        else:
            self.list.append(node.name())

    def get(self):
        """ the list of node names """
        return self.list

if ip.OD_MODE:
    resources = ResourcesEMOS()
else:
    resources = Resources() # set by importer module

#############################################################

if __name__ == "__main__":
    unittest.main()
