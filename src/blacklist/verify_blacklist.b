!
!	 Written by an automatic conversion program, version 3
!
!
!	 File converted from the file "old_blacklist"
!

! FAILCODE :
const monthly = 1;
const constant = 2;
const experimental = 3;
const whitelist = 4;

! OBSTYP :
const synop = 1;
const airep = 2;
const satob = 3;
const dribu = 4;
const temp = 5;
const pilot = 6;
const satem = 7;
const paob = 8;
const scatt = 9;

! CODTYP : none

! INSTRM : none

! VARIAB :
const u = 3;
const v = 4;
const z = 1;
const dz = 57;
const rh = 29;
const q = 7;
const pwc = 9;
const rh2m = 58;
const t = 2;
const td = 59;
const t2m = 39;
const td2m = 40;
const ts = 11;
const ptend = 30;
const w = 60;
const ww = 61;
const vv = 62;
const ch = 63;
const cm = 64;
const cl = 65;
const nh = 66;
const nn = 67;
const hshs = 68;
const c = 69;
const ns = 70;
const s = 71;
const e = 72;
const tgtg = 73;
const spsp1 = 74;
const spsp2 = 75;
const rs = 76;
const eses = 77;
const is = 78;
const trtr = 79;
const rr = 80;
const jj = 81;
const vs = 82;
const ds = 83;
const hwhw = 84;
const pwpw = 85;
const dwdw = 86;
const gclg = 87;
const rhlc = 88;
const rhmc = 89;
const rhhc = 90;
const n = 91;
const snra = 92;
const ps = 110;
const dd = 111;
const ff = 112;
const rawbt = 119;
const rawra = 120;
const satcl = 121;
const scatss = 122;
const du = 5;
const dv = 6;
const u10m = 41;
const v10m = 42;
const rhlay = 19;
const auxil = 200;
const cllqw = 123;
const scatdd = 124;
const scatff = 125;

! LSMASK :
const sea = 0;
const land = 1;

! PPCODE :
const psealev = 0;
const pstalev = 1;
const g850hpa = 2;
const g700hpa = 3;
const p500gpm = 4;
const p1000gpm = 5;
const p2000gpm = 6;
const p3000gpm = 7;
const p4000gpm = 8;
const g900hpa = 9;
const g1000hpa = 10;
const g500hpa = 11;

! VERT_CO:
const pressure = 1;
const height = 2;
const tovs_cha = 3;
const scat_cha = 4;

! External variables (non-special):
external obstyp;
external_CHAR statid;
external codtyp;
external instrm;
external date;
external time;
external lat;
external lon;
external stalt;
external modoro;
external lsmask;
external rad;

! External variables (SPECIAL):
external variab is SPECIAL;
external vert_co is SPECIAL;
external press is SPECIAL;
external press_rl is SPECIAL;
external ppcode is SPECIAL;
external obs_value is SPECIAL;
external obs_departure is SPECIAL;
external modps is SPECIAL;

if ( OBSTYP = synop ) then
   if   VARIAB in ( u10m, v10m )
   and  STATID in ( "    3F0C", "    5MXH", "    9309", "    9VNW", "    CGUM",
                    "    CTFV", "    D5ND", "    DFCG", "    ELLE", "    FNBR",
                    "    FNIH", "    H9BQ", "    HPEW", "    HSBN", "    LACF",
                    "    OVLQ", "    PJGK", "    S6HM", "    SXVS", "    SXYY",
                    "    SYFT", "    UHAJ", "    V2OM", "    VGFJ", "    VGLZ",
                    "    VJBE", "    VJWY", "    VLKG", "    VMGW", "    VNGH",
                    "    VRSM", "    XYKH", "    XYKM", "    Y4HM", "    ZMFL",
                    "   20106", "   21004", "   3EIK8", "   3EVY8", "   3FCN3",
                    "   3FJF3", "   46003", "   46013", "   46023", "   46027",
                    "   46035", "   46053", "   46146", "   46182", "   46204",
                    "   46205", "   46206", "   46207", "   62108", "   62124",
                    "   63115", "   91762", "   C6BK3", "   C6KF2", "   ELID3",
                    "   ELIQ7", "   ELJP3", "   ELLE9", "   LAKZ4", "   LMWO3",
                    "   TEST2", "   WL397", "   WQZ96")
   then fail(); endif;

   if   VARIAB in ( z, ps )
   and  STATID in ( "     OBS", "     XXX", "    3ELC", "    6WAE", "    9MSS",
                    "    ATQM", "    ATRK", "    ATSR", "    C6BB", "    C6QK",
                    "    CNJB", "    COOK", "    D5NE", "    D7YG", "    D9TK",
                    "    D9ZZ", "    DMZL", "    DVRF", "    EIQB", "    EIQJ",
                    "    EMMD", "    EOGP", "    ERER", "    ERSO", "    ESAJ",
                    "    ESAX", "    ESBI", "    ESCA", "    ESDI", "    ESDR",
                    "    ESOZ", "    ESXD", "    EUAF", "    EUXZ", "    EVCU",
                    "    EVMA", "    EVPW", "    EWCU", "    EWJR", "    EWWJ",
                    "    FNEH", "    KDGR", "    KEBA", "    KGOP", "    KHLN",
                    "    KNDM", "    KPTB", "    KRHZ", "    KXDB", "    LAWQ",
                    "    LYDM", "    NODZ", "    PESF", "    PPRG", "    SXMA",
                    "    TFLE", "    UBHT", "    UBMU", "    UBRJ", "    UBSR",
                    "    UEEQ", "    UFAA", "    UFKA", "    UFLS", "    UFOJ",
                    "    UFVK", "    UGWB", "    UHLW", "    UHPF", "    UHUN",
                    "    UHZK", "    UHZM", "    UIGR", "    UIQL", "    UIVF",
                    "    UJDE", "    UJEC", "    UJGK", "    UJLR", "    UJMY",
                    "    UJXW", "    UKPG", "    UKTV", "    ULDZ", "    ULYT",
                    "    UNJN", "    UNSU", "    UNWJ", "    UNWQ", "    UNWZ",
                    "    UOOO", "    UOVE", "    UPHI", "    UPIU", "    UQIK",
                    "    UQJK", "    UQPS", "    UQRA", "    URDP", "    URVY",
                    "    URVZ", "    URWG", "    USBZ", "    USCC", "    USNG",
                    "    USVZ", "    USWZ", "    UTTQ", "    UUBU", "    UUGI",
                    "    UUJV", "    UULE", "    UUOD", "    UUSU", "    UVCD",
                    "    UVGB", "    UVQI", "    UVZP", "    UWQZ", "    UWUA",
                    "    UWYS", "    UYDW", "    UYEH", "    UYHW", "    UYJL",
                    "    UYKD", "    UYUY", "    UYWX", "    UYYI", "    UZMH",
                    "    UZZF", "    V2EF", "    VGGB", "    VGSS", "    VLHJ",
                    "    VONK", "    VPHW", "    VRKO", "    VTBQ", "    VTKW",
                    "    VVGC", "    WCYQ", "    WCZB", "    WTEF", "    Y4HP",
                    "    YCTD", "    YDNP", "    YLBB", "    ZSBK", "    ZTBH",
                    "    ZTCD", "    ZTFM", "    ZTHP", "    uove", "   08117",
                    "   08141", "   08233", "   08515", "   08583", "   13352",
                    "   16227", "   16614", "   3EAY5", "   3EJH6", "   3ESE9",
                    "   3EUO5", "   3EWV5", "   3FCU3", "   3FDL3", "   3FJJ3",
                    "   3FSB3", "   41030", "   41624", "   42970", "   43321",
                    "   52602", "   62112", "   62118", "   62145", "   62301",
                    "   62407", "   62410", "   63102", "   63103", "   63108",
                    "   63160", "   63402", "   63478", "   64507", "   71604",
                    "   71817", "   76750", "   76855", "   80432", "   82113",
                    "   82425", "   82610", "   82668", "   82704", "   82994",
                    "   83264", "   83611", "   83827", "   84444", "   84472",
                    "   85154", "   85201", "   85230", "   86011", "   88902",
                    "   89544", "   9HOJ3", "   9HYZ3", "   9MAV3", "   BUCK/",
                    "   C6BT8", "   C6FA6", "   C6KE8", "   C6KI6", "   C6KM6",
                    "   C6KQ9", "   CFD34", "   CG238", "   CG284", "   CG296",
                    "   CZ974", "   DCGDT", "   ELDB7", "   ELEW9", "   ELJE3",
                    "   ELJP2", "   ELPP9", "   LAOO4", "   MOSST", "   OVRE2",
                    "   P3NE5", "   P3NG5", "   P3ZL4", "   VRUA4", "   VX609",
                    "   WA846", "   WCB58", "   WE380", "   WE487", "   WM546",
                    "   WTC94", "   WXY62", "   WYS32", "   WZE49", "   ZCAM9")
   then fail(); endif;

   if   VARIAB in ( z, ps, u10m, v10m )
   and  STATID in ( "    ELIQ", "    NRKP", "    TEST", "    UGPA", "    UROU",
                    "    UVJD", "   3ELS2", "   62302", "   63116", "   63118",
                    "   ELBX3")
   then fail(); endif;

return; endif;

if ( OBSTYP = airep ) then
   if  (VARIAB = t)
   and  STATID in ( "  N...UA", "  N326UA", "  N503US", "  N907UA", "  N916UA",
                    "  N918UA", "  N919UA", "  N920UA", "  N922UA", "  N923UA",
                    "  N926UA", "  N928UA", "  N929UA", "  N930UA", "  N931UA",
                    "  N932UA", "  N937UA", "  N938UA", "  N940UA", "  N941UA",
                    "  N942UA", "  N944UA", "  N946UA", "  N947UA", "  N948UA",
                    "  N949UA", "  N954UA", "  N956UA", "  N957UA", "  UAL...",
                    " KL100FA", " KL114FO", " KL132CC", " UAL....", "BA001LLZ",
                    "BA025LFZ", "KL012UMZ")
   then fail(); endif;

   if   VARIAB in ( u, v )
   and  STATID in ( "  AN0160", "  AN0483", "  N151UA", "  N152UA", "  N389UA",
                    "  N508UA", "  N587UA", "  N600DA", "  N913DE", "  N914DE",
                    "  N915DE", "  N917DE", "  N918DE", "  N919DE", "  QF0003")
   then fail(); endif;

   if   STATID in ( "  N9..DL", "  N917UA", "  N921UA", "  N945UA", "  O970DL",
                    " KL131CB", "SV003ISZ", "XXXXXXXX")
   then fail(); endif;

   if      ( 59 >= PRESS >= 10 )
   and  STATID = "  ......"
   then fail(); endif;

   if     (  ( LAT < -90 or LAT > 90 )   or ( -80 < LON < -40 ) )
   and  STATID = "   NWA74"
   then fail(); endif;

return; endif;

if ( OBSTYP = satob ) then
   if   STATID in ( "     ///", "     0//", "     044", "     045", "     054",
                    "     055", "     401", "     420", "     460", "     480")
   then fail(); endif;

   if     (  ( LAT < -50 or LAT > 50 )   or ( -170 < LON < 90 ) )
   and  STATID = "     103"
   then fail(); endif;

   if     (  ( LAT < -50 or LAT > 50 )   or ( -170 < LON < 90 ) )
   and  STATID = "     104"
   then fail(); endif;

   if     (  ( LAT < -50 or LAT > 50 )   or ( -20 < LON < 170 ) )
   and  STATID = "     200"
   then fail(); endif;

   if     (  ( LAT < -50 or LAT > 50 )   or ( LON < -50 or LON > 50 ) )
   and  STATID = "     001"
   then fail(); endif;

   if     (  ( LAT < -50 or LAT > 50 )   or ( LON < -50 or LON > 50 ) )
   and  STATID = "     002"
   then fail(); endif;

   if     (  ( LAT < -50 or LAT > 50 )   or ( LON < -50 or LON > 50 ) )
   and  STATID = "     003"
   then fail(); endif;

   if     (  ( LAT < -50 or LAT > 50 )   or ( LON < -50 or LON > 50 ) )
   and  STATID = "     004"
   then fail(); endif;

   if     (  ( LAT < -50 or LAT > 50 )   or ( LON < -50 or LON > 50 ) )
   and  STATID = "     005"
   then fail(); endif;

   if     (  ( LAT < -50 or LAT > 50 )   or ( LON < -50 or LON > 50 ) )
   and  STATID = "     024"
   then fail(); endif;

   if     (  ( LAT < -50 or LAT > 50 )   or ( LON < -50 or LON > 50 ) )
   and  STATID = "     025"
   then fail(); endif;

return; endif;

if ( OBSTYP = dribu ) then
   if   VARIAB in ( u, v )
   and  STATID in ( "   21528", "   41522", "   42027", "   44741", "   44769",
                    "   44777", "   44778", "   46527", "   46657", "   51006",
                    "   51301", "   52008", "   52540", "   55578", "   55580",
                    "   56513", "   62509", "   62695", "   62696", "   64544")
   then fail(); endif;

   if   VARIAB in ( z, ps )
   and  STATID in ( "    DVRF", "   21525", "   21534", "   25547", "   44760",
                    "   44766", "   47559", "   48546", "   48565", "   52523",
                    "   53512", "   56515", "   62517", "   63118", "   65593",
                    "   71541", "   71556")
   then fail(); endif;

   if   VARIAB in ( z, ps, u, v )
   and  STATID in ( "   41525", "   62508")
   then fail(); endif;

return; endif;

if ( OBSTYP = temp ) then
   if  (VARIAB = z)
   and  STATID in ( "    ERES", "    UMAY", "    UMFW", "   22271", "   22522",
                    "   23418", "   26258", "   29282", "   31004", "   31168",
                    "   31707", "   33658", "   33791", "   34247", "   34731",
                    "   37054", "   37549", "   38613", "   41594", "   41883",
                    "   42101", "   42182", "   42314", "   42361", "   42397",
                    "   42492", "   42647", "   42667", "   42700", "   42779",
                    "   42809", "   42867", "   42971", "   43003", "   43041",
                    "   43128", "   43150", "   43185", "   43192", "   43279",
                    "   43285", "   43295", "   43311", "   43333", "   43346",
                    "   43353", "   43369", "   43371", "   43466", "   44212",
                    "   44231", "   44277", "   44373", "   48820", "   54135",
                    "   54337", "   54497", "   62306", "   63533", "   67774",
                    "   68240", "   80398", "   89050", "   94750", "   96237",
                    "   97180", "   97372", "   97560")
   then fail(); endif;

   if  (VARIAB = z)
   and ( TIME = 00000 )
   and  STATID = "   37260"
   then fail(); endif;

   if  (VARIAB = z)
   and ( TIME = 00000 )
   and  STATID = "   62010"
   then fail(); endif;

   if  (VARIAB = z)
   and ( TIME >= 230000 or TIME <= 00000 )
   and  STATID = "   70414"
   then fail(); endif;

   if  (VARIAB = z)
   and ( 70 >= PRESS >= 10 )
   and  STATID = "   76394"
   then fail(); endif;

   if  (VARIAB = z)
   and ( 100 >= PRESS >= 10 )
   and  STATID = "   86218"
   then fail(); endif;

   if  (VARIAB = z)
   and ( 150 >= PRESS >= 10 )
   and  STATID = "   70308"
   then fail(); endif;

   if  (VARIAB = z)
   and ( 150 >= PRESS >= 10 )
   and  STATID = "   70316"
   then fail(); endif;

   if  (VARIAB = z)
   and ( 150 >= PRESS >= 10 )
   and  STATID = "   70350"
   then fail(); endif;

   if  (VARIAB = z)
   and ( 150 >= PRESS >= 10 )
   and  STATID = "   83746"
   then fail(); endif;

   if   VARIAB in ( u, v )
   and  STATID in ( "    ZDLG", "    ZSAF", "   03501", "   17240", "   17280",
                    "   17352", "   24641", "   37789", "   40430", "   40841",
                    "   41256", "   41404", "   41530", "   41661", "   41780",
                    "   48407", "   60191", "   60210", "   60566", "   60571",
                    "   60590", "   60620", "   60630", "   60769", "   61024",
                    "   64910", "   67666", "   67843", "   68054", "   68174",
                    "   74341", "   74357", "   74431", "   74433", "   74437",
                    "   74440", "   74445", "   74449", "   74530", "   74533",
                    "   74541", "   74542", "   74546", "   74550", "   74551",
                    "   74556", "   74604", "   74629", "   74630", "   74640",
                    "   74647", "   74648", "   74649", "   74662", "   74731",
                    "   74735", "   74750", "   74752", "   74753", "   74769",
                    "   82599", "   82900", "   82965", "   85201", "   85543",
                    "   87047", "   87344", "   87418", "   89664", "   91557",
                    "   91954", "   93072", "   93431", "   93769", "   96035",
                    "   96935", "   98223")
   then fail(); endif;

   if   VARIAB in ( u, v )
   and ( TIME = 00000 )
   and  STATID = "   40875"
   then fail(); endif;

   if   VARIAB in ( u, v )
   and ( TIME = 00000 )
   and  STATID = "   41024"
   then fail(); endif;

   if   VARIAB in ( u, v )
   and ( PRESS = 10 )
   and  STATID = "   68263"
   then fail(); endif;

   if   VARIAB in ( u, v )
   and ( PRESS = 10 )
   and  STATID = "   68424"
   then fail(); endif;

   if   VARIAB in ( u, v )
   and ( PRESS = 10 )
   and  STATID = "   68461"
   then fail(); endif;

   if   VARIAB in ( u, v )
   and ( PRESS = 10 )
   and  STATID = "   68512"
   then fail(); endif;

   if   VARIAB in ( u, v )
   and ( PRESS = 10 )
   and  STATID = "   68538"
   then fail(); endif;

   if   VARIAB in ( u, v )
   and ( PRESS = 10 )
   and  STATID = "   68588"
   then fail(); endif;

   if   VARIAB in ( u, v )
   and ( PRESS = 10 )
   and  STATID = "   68816"
   then fail(); endif;

   if   VARIAB in ( u, v )
   and ( PRESS = 10 )
   and  STATID = "   68842"
   then fail(); endif;

   if   VARIAB in ( u, v )
   and ( PRESS = 10 )
   and  STATID = "   68994"
   then fail(); endif;

   if   VARIAB in ( u, v )
   and ( 1000 >= PRESS >= 900 )
   and  STATID = "   68906"
   then fail(); endif;

   if   VARIAB in ( u, v, z )
   and  STATID in ( "   15480", "   23933", "   27196", "   27995", "   29572",
                    "   31960", "   37985", "   41977", "   42027", "   42339",
                    "   42369", "   42379", "   42410", "   42701", "   42724",
                    "   42875", "   43014", "   44288", "   48327", "   62378",
                    "   82824", "   96163", "   97014")
   then fail(); endif;

   if   VARIAB in ( u, v, z )
   and ( 99 >= PRESS >= 10 )
   and ( TIME = 120000 )
   and  STATID = "   17030"
   then fail(); endif;

return; endif;

if ( OBSTYP = pilot ) then
   if   VARIAB in ( u, v )
   and  STATID in ( "    ZDLG", "   03501", "   15480", "   17030", "   17240",
                    "   17280", "   17352", "   23933", "   24641", "   27196",
                    "   27995", "   29572", "   31960", "   37789", "   37985",
                    "   40841", "   41256", "   41404", "   41530", "   41661",
                    "   41780", "   41977", "   42027", "   42339", "   42369",
                    "   42379", "   42410", "   42701", "   42724", "   42875",
                    "   43014", "   44288", "   48327", "   48407", "   60191",
                    "   60210", "   60566", "   60571", "   60590", "   60620",
                    "   60630", "   60769", "   61024", "   62378", "   64910",
                    "   67666", "   67843", "   68054", "   68174", "   68994",
                    "   74341", "   74357", "   74431", "   74433", "   74437",
                    "   74440", "   74445", "   74449", "   74530", "   74533",
                    "   74541", "   74542", "   74546", "   74550", "   74551",
                    "   74556", "   74604", "   74629", "   74630", "   74640",
                    "   74647", "   74648", "   74649", "   74662", "   74731",
                    "   74735", "   74750", "   74752", "   74753", "   74769",
                    "   82599", "   82824", "   82900", "   82965", "   85201",
                    "   85543", "   87047", "   87344", "   87418", "   89664",
                    "   91557", "   91954", "   93072", "   93431", "   93769",
                    "   96035", "   96163", "   96935", "   97014", "   98223")
   then fail(); endif;

   if   VARIAB in ( u, v )
   and ( TIME = 00000 )
   and  STATID = "   40430"
   then fail(); endif;

   if   VARIAB in ( u, v )
   and ( TIME = 00000 )
   and  STATID = "   40875"
   then fail(); endif;

   if   VARIAB in ( u, v )
   and ( TIME = 00000 )
   and  STATID = "   41024"
   then fail(); endif;

   if   VARIAB in ( u, v )
   and ( PRESS = 10 )
   and  STATID = "   68263"
   then fail(); endif;

   if   VARIAB in ( u, v )
   and ( PRESS = 10 )
   and  STATID = "   68424"
   then fail(); endif;

   if   VARIAB in ( u, v )
   and ( PRESS = 10 )
   and  STATID = "   68461"
   then fail(); endif;

   if   VARIAB in ( u, v )
   and ( PRESS = 10 )
   and  STATID = "   68512"
   then fail(); endif;

   if   VARIAB in ( u, v )
   and ( PRESS = 10 )
   and  STATID = "   68538"
   then fail(); endif;

   if   VARIAB in ( u, v )
   and ( PRESS = 10 )
   and  STATID = "   68588"
   then fail(); endif;

   if   VARIAB in ( u, v )
   and ( PRESS = 10 )
   and  STATID = "   68816"
   then fail(); endif;

   if   VARIAB in ( u, v )
   and ( PRESS = 10 )
   and  STATID = "   68842"
   then fail(); endif;

   if   VARIAB in ( u, v )
   and ( 1000 >= PRESS >= 900 )
   and  STATID = "   68906"
   then fail(); endif;

return; endif;

if ( OBSTYP = satem ) then
   if   STATID in ( "      00", "      03", "      04", "      05", "      06",
                    "      07", "      08", "      09", "      10", "      11",
                    "      12", "      13", "      14", "      15", "      16",
                    "      17", "      18", "      19", "      20", "      21",
                    "      22", "      23", "      24", "      25", "      26",
                    "      27", "      28", "      29", "      30", "      31",
                    "      32", "      33", "      34", "      35", "      38",
                    "      39", "      40", "      41", "      42", "      43",
                    "      44", "      45", "      46", "      47", "      48",
                    "      49", "      50", "      51", "      52", "      53",
                    "      54", "      55", "      56", "      57", "      58",
                    "      59", "      60", "      61", "      62", "      63",
                    "      64", "      65", "      66", "      67", "      68",
                    "      69", "      70", "      71", "      72", "      73",
                    "      74", "      75", "      76", "      77", "      78",
                    "      79", "      80", "      81", "      83", "      84",
                    "      85", "      86", "      87", "      88", "      89",
                    "      90", "      91", "      92", "      93", "      94",
                    "      95", "      96", "      97", "      98", "      99",
                    "     200", "     203", "     204", "     205", "     206",
                    "     207", "     208", "     209")
   then fail(); endif;

return; endif;

