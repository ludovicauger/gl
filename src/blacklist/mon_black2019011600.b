!##################################################################
!  Monthly blacklisting for SCAT only ----------------------------
!##################################################################
if (OBSTYP = scatt) then
   ! exit ERS and QuikSCAT blacklist scatterometer here
return; endif;
!##################################################################
!  Monthly blacklisting for SATELLITE RADIANCES AND RETRIEVALS ---
!##################################################################
if (OBSTYP = satem) then
   ! exit blacklist processing here
return; endif;
!##################################################################
!  Monthly blacklisting for SATOBs only --------------------------
!##################################################################
if (OBSTYP = satob) then
   ! exit blacklist processing here
return; endif;

!##################################################################
!  Monthly blacklisting for SYNOPs only --------------------------
!##################################################################
if ( OBSTYP = synop ) then

   ! BUFR SYNOP
  if CODTYP in (170) then
   ! Allow various BUFR SYNOP reports
   if STATID notin ("   0....","   10...","   11...","   12...","   13602",
                    "   14...","   15...","   16...","   17015","   17066",
                    "   17094","   17143","   17242","   17256","   17257",
                    "   17261","   17371","   17500","   17505","   17510",
                    "   17515","   17521","   17530","   17535","   17540",
                    "   17550","   17572","   176..","   20...","   21...",
                    "   22...","   23...","   24...","   25...","   26...",
                    "   27...","   28...","   29...","   30...","   31919",
                    "   33...","   34...","   40...","   44517","   45045",
                    "   47625","   47946","   48...","   58652","   60001",
                    "   60008","   60012","   60018","   60032","   60033",
                    "   60034","   60040","   60120","   60136","   60146",
                    "   60158","   60160","   60165","   60178","   60192",
                    "   60200","   60250","   60320","   60338","   60368",
                    "   60377","   60387","   60405","   60410","   60415",
                    "   60476","   60481","   60545","   61...","   63619",
                    "   63624","   63710","   63737","   63741","   63742",
                    "   63766","   63820","   70...","   71...","   72...",
                    "   73001","   73005","   76558","   78...","   81401",
                    "   81406","   81408","   81415","   84407","   84442",
                    "   84479","   84682","   84742","   84759","   85407",
                    "   85416","   85419","   85443","   85471","   85484",
                    "   85504","   85535","   85566","   85567","   85568",
                    "   85569","   85570","   85571","   85619","   85670",
                    "   85704","   85743","   85745","   85764","   85798",
                    "   85817","   85900","   85926","   85928","   85933",
                    "   85938","   88...","   89064","   89096","   89507",
                    "   91...","   92...","   93...","   94...","   95...",
                    "   97790","   48838","   60253","   73018","   73030")

   then fail(); endif;
  endif;
   ! Use limited BUFR SHIP data
   if CODTYP in (182) then
     if STATID notin ("    LF.."," MERFR..","     OBA","    DBND",
                      "    LF3J","   66023"," 6201066"," BATEU03"," EUC...." )
     then fail(); endif;
   endif;


!  Following block is for catalogue changes. 

   if STATID in   ( "   01039","   01091","   01136","   02749","   04144",
                    "   06613","   06614","   06654","   06665","   06713",
                    "   06774","   07101","   07228","   07439","   07593",
                    "   33511","   33516","   33517","   33518",
                    "   34434","   38313","   41248","   41269",
                    "   41282","   41286","   41290","   41297","   41299",
                    "   41302","   41306","   56492",
                    "   56977","   60540","   60619","   60621","   60645",
                    "   60662","   60677","   60679","   60692","   63661",
                    "   63723","   65536","   67309","   68394","   71533",
                    "   71654","   84132","   89776","   91578","   91933",
                    " MERFR06","   00...","   11433","   11519",
                    "   22008","   24122","   24947","   25403","   26075",
                    "   26425","   26429","   27713","   28695","   30557",
                    "   47776","   68588","   87934","   95826")
   then fail(); endif;

! -------- SYNOP/SHIP 10m wind ----------------

   if   VARIAB in ( u10m, v10m )  
   and  STATID in ( "   01010","   01018","   01036","   01037","   01229",
                    "   01336","   01345","   01363","   01429","   02868",
                    "   02985","   02986","   06215","   06438","   06439",
                    "   06703","   06721","   06789","   06790","   10548",
                    "   10761","   10771","   10840","   11306","   11356",
                    "   11366","   26058","   26422","   28900","   2GYL6",
                    "   2HFZ6","   2IYG5","   3EED2","   3FAE4","   3FFL8",
                    "   3FSV5","   41850","   41851","   41856","   41881",
                    "   41888","   41927","   41938","   44008",
                    "   48034","   48039","   48043",
                    "   48052","   48055","   48065","   48092","   51334",
                    "   53798","   53898","   54094","   54218","   54386",
                    "   56684","   56739","   57290","   57633","   57662",
                    "   5BYB4","   5BZN3","   62123","   67201","   67250",
                    "   67262","   67271","   67291","   67301","   67305",
                    "   67327","   71031","   71220","   71366","   71587",
                    "   71595","   71597","   71637","   71643","   71645",
                    "   71693","   71921","   72494","    7JSR","    7JVS",
                    "   88870","   88881","   88894","   89648","   89859",
                    "   94105","   94293","   94348","   94349"," 9HA2583",
                    " 9HA3097"," 9HA3373","   9HJD9","  9V2735","  9V2737",
                    "  9V2775","  9V2911","  9V8585","  9V9040","  9V9132",
                    "  9V9375","  9V9376","  9V9574","   9VDD3","   9VIC4",
                    "   9VKU8","   A8CF3","   A8GU8","   A8HI8","   A8IF2",
                    "   A8JE6","   A8LO9","   A8PQ7","   A8WP6","   A8ZA8",
                    "    AUCU","    AUXE"," BATFR29"," BATFR45","    BKIE",
                    "    BLHI","    BPBA","    BPBB","   C6BH8","   C6BR3",
                    "   C6CU6","   C6CX3","   C6FM8","   C6FM9","   C6FN5",
                    "   C6FR6","   C6FT7","   C6KD9","   C6NZ3","   C6SD9",
                    "   C6SW3","   C6TQ3","   C6UB2","   C6VG7","   C6VV8",
                    "   C6XE9"," CFN3031","    CGCB","    CGHL","   CQIH5",
                    "  CZ3695","   D5DS3","   D5KF6","   DCPX2",
                    "   DGZS2","    DHBN","   DIGY2","   DITL2","   ELPX7",
                    "   ELQQ4","   ELZU2"," EUCDE09","    H9TE","    ICJA",
                    "    J8NW","    J8NX","    J8PD","   J8PE3","   LAOX5",
                    "   LAQM7","   LAZV5","    LF5A","   MGSH7","   MHNN5",
                    "    MPRZ","    ONGR","    ONHA","   OXFU2","   OZDB2",
                    "    PBIG","    PDHW","    PHET","    SLKQ","   SPREP",
                    "   STORM"," TBWUK37"," TBWUK71"," TBWUK81","    UBXS",
                    "    UCTS","    UCUD","    UGYU","    UHOW","   V7BY3")
   then fail(); endif;


   if   VARIAB in ( u10m, v10m )
   and  STATID in  ("   V7GR8","   V7SY6","   V7ZZ5","    VCBW",
                    "   VRBI8","   VRDU9","   VRFS2","   VRFU9","   VRHE3",
                    "   VRID2","   VRID2","   VRIR7","   VRIZ5","   VRIZ9",
                    "   VRKB8","   VRLL2","   VRMA2","   VRMV6","   VRMW7",
                    "   VRNM9","   VRRB5","   VRRB6","   VRRI4","   VRVP2",
                    "   VRWL4","   VRWW5","   VRYO9","   VRZQ8","   VRZQ9",
                    "    VTFG","    VTJR","    VTSJ","    VTWS","    VTXB",
                    "    VWSK","    VWSM","    VWXS","    WAAT",
                    "    WAHG"," WBP3396","  WC5932"," WCX9106"," WDB3161",
                    " WDB5483"," WDC6644"," WDD2876"," WDD3825"," WDD3826",
                    "    WDDI"," WDG8555"," WDJ2573"," WZE4539","    WZZF",
                    "    XJAB","     XXX","   YJQN7","   ZCBU5","   ZCDD6",
                    "   ZCDG4","   ZCDI4","   ZCDP8","   ZCDY2","   ZCEF6",
                    "  ZM7552","    ONHD","    VOLG","   MGRX2","    BLHQ",
                    "    WPTC","   3EBL5","   A8MH2","   C6TQ6","   V7UU4",
                    "   VRCU7"," MERFR22"," TBWUK96"," WDH7559","    BKIZ",
                    "    LF3I","   3FAR9","   C6QM8","   DSQL7","   MAOS2",
                    "   OWAY2","   V7IK7","    WLMQ","    WMDQ","   9HOF8",
                    "  9V2728","  9V9290","  9V9403"," TBWUK49"," TBWUK75")
   then fail(); endif;   
   
   
! -------- SYNOP/SHIP z and ps ----------------
   
   if   VARIAB in ( z, ps )
   and  STATID in  ("   00000","   01018","   01027","   01036","   01037",
                    "   01043","   01084","   01133","   01146","   01148",
                    "   01192","   01229","   01239","   01250","   01270",
                    "   01272","   01308","   01314","   01315","   01336",
                    "   01342","   01345","   01346","   01365","   01371",
                    "   01381","   01382","   01387","   01413","   01414",
                    "   01418","   01419","   01426","   01429","   01444",
                    "   01449","   01453","   01460","   01462","   01463",
                    "   01464","   01485","   01489","   02210","   02718",
                    "   02744","   02764","   02858","   02859","   02860",
                    "   02868","   02890","   02906","   02946","   02949",
                    "   03346","   04017","   04122","   04126","   04158",
                    "   04162","   06438","   06439","   06458","   06477",
                    "   06640","   06707","   06721","   06790","   08103",
                    "   08145","   08146","   08150","   08159","   08275",
                    "   08345","   08414","   08486","   10906","   11116",
                    "   11306","   13610","   14443","   14474",
                    "   14543","   14650","   15023","   15162","   15600",
                    "   16014","   16058","   16059","   16060","   16066",
                    "   16111","   16123","   16129","   16171","   16204",
                    "   16214","   16314","   16318","   16450","   16613",
                    "   16642","   16759","   17203","   17371","   24449",
                    "   24585","   24588","   26714","   26729","   29833",
                    "   2FRE8","   2FRK8","   30198","   30385","   31123",
                    "   35167","   35334","   35475","   35662","   36026",
                    "   36091","   36197","   36278","   36307","   36785",
                    "   36856","   37409","   37514","   37575","   37729",
                    "   37735","   37756","   38313","   38719","   38744",
                    "   38836","   38844","   38846","   38847","   38932",
                    "   38947","   38954","   3ENU5","   3FAR9","   3FCJ9",
                    "   3FSV5","   3FZO8","   40066","   40250","   40310",
                    "   40553","   40586","   40590","   40602","   40621",
                    "   40622","   40642","   40723","   40835","   40942",
                    "   40945","   41257","   41515","   41560","   41696",
                    "   41710","   41739","   41744","   41850",
                    "   41927","   42044","   42081","   42083","   42147",
                    "   42407","   42499","   42546","   42559",
                    "   42562","   42665","   42672","   42674","   42709",
                    "   42771","   42776","   43011","   43076","   43110",
                    "   43177","   43257","   43287","   43291","   43317")
   then fail(); endif;                                        
                    
   if   VARIAB in ( z, ps )
   and  STATID in  ("   43340","   43341","   43479","   44062","   44272",
                    "   44416","   44424","   46128","   47014",
                    "   47022","   47037","   47050","   47067","   47075",
                    "   48001","   48030","   48034","   48035","   48039",
                    "   48043","   48051","   48052","   48055","   48065",
                    "   48072","   48101","   48838","   48925","   48928",
                    "   48945","    4XIS","   51053","   51467","   54386",
                    "   56144","   57731","   57776","   58652","   60005",
                    "   60419","   60437","   60518","   60560","   60602",
                    "   60611","   60640","   60731","   61437","   61497",
                    "   61499","   61660","   61731","   61995","   62123",
                    "   62147","   62159","   62271","   63333","   63334",
                    "   63471","   64049","   64507","   64512","   65046",
                    "   65213","   65450","   67085","   67201","   67223",
                    "   67231","   67250","   67271","   67285","   67291",
                    "   67301","   67305","   68030","   68268","   68296",
                    "   68299","   68328","   68396","   68549","   68823",
                    "   68925","   70260","   71020","   71028","   71048",
                    "   71094","   71112","   71114","   71211","   71220",
                    "   71335","   71464","   71498","   71507","   71533",
                    "   71548","   71604","   71645","   71649","   71680",
                    "   71812","   71826","   71855","   71856","   71971",
                    "   71981","   71986","   72314","   72376","   72406",
                    "   72407","   72506","   72570","   76491","   76632",
                    "   76640","   76683","   78627","   78714","   80415",
                    "   80447","   82067","   82096","   82113","   82188",
                    "   82263","   82562","   82610","   82994","   83117",
                    "   83292","   83309","   83361","   83599","   83927",
                    "   83970","   84036","   84045","   84050","   84056",
                    "   84076","   84132","   84135","   84140","   84143",
                    "   84160","   84265","   84472","   84474","   84686",
                    "   84688","   85139","   85141","   85312","   85864",
                    "   85892","   85896","   85930","   86185","   86192",
                    "   86234","   86268","   87800","   88870","   89324",
                    "   89376","   89614","   89659","   89661",
                    "   89768","   89832","   89864","   89865",
                    "   91367","   91650","   91772","   93008","   94348",
                    "   94349","   94782","   94807","   95392","   97028",
                    " 9HA3417"," 9HA3667","  9V2735",
                    "  9V2739","  9V2775","  9V2782","  9V2909","  9V2911",
                    "  9V8208","  9V8839","  9V9040","  9V9132","  9V9287")
   then fail(); endif;                       
                    
   if   VARIAB in ( z, ps )
   and  STATID in  ("  9V9373","  9V9376","  9V9401","  9V9926",
                    "   9VDD3","   A8KX2","   A8PQ3","   A8PQ5","   A8PQ8",
                    "   A8RW2","   A8RW4","   A8SG8","   A8SZ7","    AUCE",
                    "    AUYL","    AVBC"," BATFR31","    BKIC",
                    "   C6AB9","   C6BH8","   C6BQ4","   C6DF6",
                    "   C6FM5","   C6FM9","   C6FZ6",
                    "   C6SI4","   C6SJ5","   C6SW3","   C6TQ6",
                    "   C6UC3","   C6UZ6","   C6VV8","   C6XE9","   C6YA7",
                    "   C6YM6","   C6ZJ5","    CCES","  CG2522","  CG2992",
                    "   CQAH9","    CTEC","   D5HF3","   D5HF4","   D5LQ8",
                    "   DSQF9","   DSQF9","   ELPX7","    H3GR",
                    "    IBCX","    ICJA","   LAJF7","   LAJS6",
                    "   LAMG7","   LAQO7","    LF4J","    ONFL",
                    "  OZ2049","    PBGJ","   S6LT4","   S6LT5","   S6LT6",
                    "    SBPT","    SDIA","    SHIP"," TBWUK76","   UBMO9",
                    "   UBRI5","   UBSH5","    UBXS","    UCTS","    UDAD",
                    "    UFJN","    UGYU","    UHOW","    UIZZ","   V7BY3",
                    "   V7FA7","   V7HU7","   V7NB9","   V7NG2","   V7RF4",
                    "   V7SY6","   V7UT7","   V7YL7","   V7YW5","   V7ZZ5",
                    "    VCJW","    VCPX","   VRBI2","   VRBJ9",
                    "   VRCI9","   VRCI9","   VRDE7","   VRDN3","   VRDU6",
                    "   VRFU8","   VRFU9","   VRGH3","   VRGO3",
                    "   VRHE3","   VRIB2","   VRIB3","   VRID2","   VRID2",
                    "   VRID5","   VRIF9","   VRIM5","   VRIR7","   VRJA4",
                    "   VRJT8","   VRKC2","   VRKE9","   VRKX7","   VRKZ9",
                    "   VRLA4","   VRLA6","   VRLL2","   VRLQ4","   VRLZ3",
                    "   VRMV6","   VRNF7","   VRNM9","   VROB9","   VRPP5",
                    "   VRPY5","   VRPY6","   VRPY7","   VRQE9","   VRQK3",
                    "   VRQS2","   VRRB5","   VRUR7","   VRVP2","   VRYO4",
                    "   VRZK9","    VTFG","    WACW","    WADY",
                    " WBS5272","  WC5932","    WCAJ"," WCV7620",
                    " WCX8884"," WCZ5535"," WDB3161"," WDB9918"," WDC6923",
                    " WDD2074"," WDF5483"," WDG8555","    WFLH","    WGAX",
                    "    WHIA","    WLPI","    WPKW"," WQZ7791","    WRJP",
                    "    WTEB"," WYT8569","   04102","   08212",
                    "   08271","   61781","   64810","   68312","   86033",
                    "   89811")
   then fail(); endif;                        

   if   VARIAB in ( z, ps )
   and  STATID in  ("    WTER","   V7GR8","   V7RF9","   V7UU4","   VRDW2",
                    "  9V9924"," 9HA3739","   04102","   40633","   41244",
                    "   61492","   63450","   71181","   82590","   83376",
                    "   83442","   89811","    7JIK","    CQHW","    ONFN",
                    "    UCQX","    WNTL","   3FFA5","   A8PQ7","   C6SY3",
                    "   C6WK7","   OWNT2","   OZWA2","   VRHQ9","   VRJS2",
                    "   VRKQ7","   VRRI5","   VRZQ8","   61421","   63332",
                    "   68269","   71872","   82564","   86285","   89646",
                    "   91676","    SLKQ","    WROT","   3FAD8","   A8SI4",
                    "   C6QM8","   C6SE7","   LAQL7","   VREO2","   24671",
                    "   29363","   30157","   36083","   51379","   55472",
                    "   68392","    KGTY","    WMMK","   9VAW6","   VRMW7",
                    "   VRNA8","   VRRP8","   VRYO8","  9V9925"," 9HA3553",
                    " 9HA4612" )
   then fail(); endif;                        
   
   
!#################################################################
!  Monthly blacklisting for METARs only --------------------------
!#################################################################

   if (CODTYP = metar) then
   ! Manual METAR data
   if (REPORTYPE = 16004)                  
   and  STATID in ( "    CWFD","    CWLY","    CYLW","    CYUS","    EGRG",
                    "    EGRT","    EKAV","    ENFB","    ENHE","    KANK",
                    "    KAVC","    KESN","    KFFM","    KFOD","    KGUC",
                    "    KJQF","    KMRN","    KMTV","    KP69","    KPWT",
                    "    KQEY","    KQTA","    KQTZ","    KSXT","    KUKF",
                    "    LFSL","    LIMY","    LIVO","    LSZL",
                    "    LTCB","    PADM","    PAHP","    PAOO","    PARS",
                    "    SBBT","    SCAP","    SLCO","    SLOR","    SPJI",
                    "    SPST","    SVAC","    SVGU","    SVMI","    SVMN",
                    "    UGMS","    VOND","    VYNT","    ENUN","    KGOV",
                    "    SBPG")
      then fail(); endif;
      
   ! Automatic METAR data
   if (REPORTYPE = 16065)
   and  STATID in  ("    CWFD","    CWLY","    CYLW","    CYUS","    EGRG",
                    "    EGRT","    EKAV","    ENFB","    ENHE","    KANK",
                    "    KAVC","    KESN","    KFFM","    KFOD","    KGUC",
                    "    KJQF","    KMRN","    KMTV","    KP69","    KPWT",
                    "    KQEY","    KQTA","    KQTZ","    KSXT","    KUKF",
                    "    LFSL","    LIMY","    LIVO","    LSZL",
                    "    LTCB","    PADM","    PAHP","    PAOO","    PARS",
                    "    SBBT","    SCAP","    SLCO","    SLOR","    SPJI",
                    "    SPST","    SVAC","    SVGU","    SVMI","    SVMN",
                    "    UGMS","    VOND","    VYNT","    ENUN","    KGOV",
                    "    SBPG")   
   then fail(); endif;
   return; endif;

return; endif;



!######################################################################
! Monthly blacklisting for Aircrafts (AIREP, ACARS and AMDAR)  
!######################################################################


if ( OBSTYP = airep ) then


   if  (VARIAB = t)   
   and  STATID in ( "     LH.","     RE.","     SA.","    AAH.","    AAR.",
                    "    ABP.","    ADH.","    AER.","    AIC.","    AIS.",
                    "    AJX.","    ANA.","    ARG.","    ARP.","    AUA.",
                    "    AVA.","    AVE.","    AVN.","    BAH.","    BLU.",
                    "    BMW.","    BOS.","    BOX.","    BPA.","    BSK.",
                    "    CAB.","    CCA.","    CGD.","    CMB.","    CNV.",
                    "    CSA.","    CSD.","    CSH.","    CUB.","    DAF.",
                    "    DCS.","    EJM.","    EUK.","    EWW.","    FKS.",
                    "    FLC.","    GES.","    GLO.","    GOL.","    HVN.",
                    "    HZA.","    HZM.","    JAS.","    LAP.","    LH..",
                    "    MAU.","    MEJ.","    MGE.","    MMO.","    NAX.",
                    "    NCA.","    NJE.","    PIR.","    RE..","    ROM.",
                    "    SA..","    SAA.","    SCX.","    SDM.","    SIO.",
                    "    SOO.","    STE.","    TAY.","    UAE.","    VDA.",
                    "    VKG.","    VVR.","    WCP.","    XAF.","    XAS.",
                    "   AAH..","   AAR..","   ABP..","   ADH..","   AER..",
                    "   AIC..","   AIS..","   AJX..","   ANA..","   ARG..",
                    "   ARP..","   AVA..","   AVE..","   AVN..","   BAH..",
                    "   BLU..","   BMW..","   BOS..","   BOX..","   BPA..",
                    "   BSK..","   CAB..","   CCA..","   CGD..","   CMB..",
                    "   CNV..","   CSA..","   CSD..","   CSH..","   CUB..",
                    "   DAF..","   DCS..","   EJM..","   EUK..","   EWW..",
                    "   FKS..","   FLC..","   GES..","   GLO..","   GOL..",
                    "   HVN..","   HZA..","   HZM..","   JAS..","   LAP..",
                    "   LH...","   MAU..","   MEJ..","   MGE..","   MMO..",
                    "   NAX..","   NCA..","   NJE..","   PIR..","   RE...",
                    "   ROM..","   SA...","   SAA..","   SCX..","   SDM..",
                    "   SIO..","   SOO..","   STE..","   TAY..","   UAE..",
                    "   VDA..","   VKG..","   VVR..","   WCP..","   XAF..",
                    "   XAS..","  AAH...","  AAR...","  ABP...","  ADH...",
                    "  AER...","  AIC...","  AIS...","  AJX...","  ANA...",
                    "  ARG...","  ARP...","  AUA...","  AVE...","  HL7718",
                    "  AVN...","  BAH...","  BLU...","  BMW...","  BOS...",
                    "  BOX...","  BPA...","  BSK...","  CAB...","  CGD...",
                    "  CMB...","  CNFLWQ","  CNV...","  CSA...","  CSD...",
                    "  CSH...","  CUB...","  DAF...","  DCS...","  EJM...")
   then fail(); endif;
   
   if  (VARIAB = t)   
   and  STATID in ( "  EUK...","  EWW...","  FKS...","  FLC...","  HL7705",
                    "  GES...","  GLO...","  GOL...","  HVN...","  HZA...",
                    "  HZM...","  JAS...","  LAP...","  LH....","  MAU...",
                    "  MEJ...","  MGE...","  MMO...","  NAX...","  NCA...",
                    "  NJE...","  PIR...","  HL7402","  HL7460","  HL7461",
                    "  RE....","  ROM...","  SAA...","  SCX...","  SDM...",
                    "  SIO...","  STE...","  TAY...","  VDA...","  VKG...",
                    "  VVR...","  WCP...","  XAF...","  XAS..."," AAH....",
                    " AAR...."," ABP...."," ADH...."," AER...."," AIC....",
                    " AIS...."," AJX...."," ANA...."," ARG...."," ARP....",
                    " AUA...."," AVA...."," AVE...."," AVN...."," BAH....",
                    " BLU...."," BMW...."," BOS...."," BOX...."," BPA....",
                    " BSK...."," CAB...."," CCA...."," CGD...."," CLEAN11",
                    " CMB...."," CNV...."," CSA...."," CSD...."," CSH....",
                    " CUB...."," DAF...."," DCS...."," EJM...."," EUK....",
                    " EWW...."," FKS...."," FLC...."," GES...."," GLO....",
                    " GOL...."," HVN...."," HZA...."," HZM...."," JAS....",
                    " LAP...."," MAU...."," MEJ...."," MGE...."," MMO....",
                    " NCA...."," NJE...."," PIR...."," ROM...."," SAA....",
                    " SCX...."," SDM...."," SIO...."," SOO...."," STE....",
                    " TAY...."," UAE...."," VDA...."," VKG...."," VVR....",
                    " WCP...."," XAF...."," XAS....","  HL7719","  PG0002",
                    "0GGL3QZA","432UILRA","44ML3RZA","45TL3RZA","5D2UNVBA",
                    "  AU0075","BR2UILZA","C2WQTRRA","CUE11WZA","CXTEILRA",
                    "E31CATJA","  EU0164","  EU0226","  EU0227","  EU0386",
                    "  EU0462","  EU0814","  EU2454","  EU8742","  PG0004",
                    "GSWGUUZA","JHOKGCZA","JNW13SJA","JP9Z584Z","JP9Z5859",
                    "JP9Z585Z","JP9Z58VZ","JP9Z5Y69","JP9ZV4XZ","JP9ZV879",
                    "JP9ZVVUZ","JP9ZVX6Z","JP9ZVX79","JP9ZVXU9","JP9ZVXXZ",
                    "JP9ZVYVZ","JQ2WQFZA","LCMUIRZA","M1213SRA","MW4JHJJA",
                    "MZCEIEZA","MZWENXBA","N3YEIEJA","N4ZGU1ZA","  NOS130",
                    "OIQJNPJA","OJ013SRA","PZWL3SRA","Q10GUWBA","QBQSS1ZA",
                    "SA5REPRA","STX13RBA","UCFWUUZA","VIDFVSJA","WPDUIJZA",
                    "YPTUIERA","YV3HUJZA","JP9Z5W79","JP9Z5W79","  PG0009",
                    "JP9Z5W79","1LLAIBJA","34DICRBA","DAVEILJA",
                    "TXQFMMZA","U0HVRMBA","STOWUURA","401STNZA","UKBLRDBA")
   then fail(); endif;   


   
   if   VARIAB in ( u, v )
   and  STATID in ( "    AUT.","    AVE.","    BAF.","    BAH.","    BAL.",
                    "    BBR.","    BMW.","    BOS.","    BPA.","    BSK.",
                    "    BVR.","    BWA.","    CAJ.","    CAO.","    CES.",
                    "    CGD.","    CMB.","    CNC.","    CNF.","    CSA.",
                    "    CSD.","    CSN.","    CTM.","    CUB.","    DCS.",
                    "    EJM.","    GES.","    GLO.","    HL..","    HZM.",
                    "    ICE.","    ICL.","    JAF.","    JAS.","    JST1",
                    "    JST2","    JST3","    JST4","    KAI.","    LAP.",
                    "    LN..","    LOT3","    LOT4","    LXJ.","    LXR.",
                    "    MAU.","    MBL.","    MEJ.","    MMO.","    MMZ.",
                    "    MON.","    MPH.","    MYT.","    NAX.","    NJE.",
                    "    NOS.","    OEI.","    PAL.","    PAQ.","    PIA.",
                    "    PIR.","    RON.","    ROY.","    SAA.","    SDM.",
                    "    SER.","    SEU.","    SHE.","    SND.","    TCX.",
                    "    TMN.","    TRE.","    TVS.","    TWY.","    VCV.",
                    "    VDA.","    VHE.","    VJT.","    VKG.","    VPC.",
                    "    VQB.","    VRG.","    WCP.","    XAF.","   AAL36",
                    "   AAL37","   AAL40","   AAL41","   AAL42","   AAL43",
                    "   AAL46","   AAL47","   AAL48","   AAL49","   AAL54",
                    "   AAL55","   AAL70","   AAL71","   AAL72","   AAL73",
                    "   AAL82","   AAL83","   AAL86","   AAL87","   AAL90",
                    "   AAL91","   AAL98","   AAL99","   ACA42","   ACA56",
                    "   ACA82","   ACA84","   ACA85","   ADH..","   AEI..",
                    "   AIS..","   ANZ27","   ANZ28","   ANZ40","   ANZ41",
                    "   ANZ45","   ANZ46","   ANZ80","   ANZ90","   ANZ95",
                    "   ANZ98","   ANZ99","   AUT..","   AVE..","   BAF..",
                    "   BAH..","   BAL..","   BAW3C","   BAW94","   BAW98",
                    "   BAW99","   BAW9E","   BAW9L","   BBR..","   BMW..",
                    "   BOS..","   BPA..","   BSK..","   BVR..","   BWA..",
                    "   CAJ..","   CAO..","   CES..","   CGD..","   CGJDR",
                    "   CGPPX","   CMB..","   CNC..","   CNF..","   CSD..",
                    "   CSN..","   CTM..","   CUB..","   DCS..","   EJM..",
                    "   FHMBY","   GES..","   GLO..","   HBJFE","   HL...",
                    "   HZM..","   ICE..","   ICL..","   JAF..","   JAS..",
                    "   KAI..","   KLM24","   KLM31","   KLM86","   LAP..",
                    "   LN...","   LOT15","   LOT16","   LOT26","   LOT27",
                    "   LOT33","   LOT34","   LOT45","   LOT46","   LXJ..",
                    "   LXR..","   MAU..","   MBL..","   MEJ..","   MMO..",
                    "   MMZ..","   MON..","   MPH..","   MYT..","   N18TM",
                    "   N628G","   N917R","   NAX..","   NJE..","   NOS..")
   then fail(); endif;

   if   VARIAB in ( u, v )   
   and  STATID in ( "   OEI..","   PAL..","   PAQ..","   PIA..","   PIR..",
                    "   PPVDR","   QFA15","   QFA16","   QFA49","   QFA50",
                    "   QFA55","   QFA56","   QFA95","   QFA96","   RON..",
                    "   ROY..","   SAA..","   SDM..","   SER..","   SEU..",
                    "   SHE..","   SND..","   TCX..","   TMN..","   TRE..",
                    "   TVS..","   TWY..","   UAL26","   UAL27","   UAL44",
                    "   UAL52","   UAL53","   UAL98","   UAL99","   VCV..",
                    "   VDA..","   VHE..","   VIR7B","   VIR8E","   VIR9M",
                    "   VJT..","   VKG..","   VPC..","   VQB..","   VRG..",
                    "   WCP..","   XAF..","   XAOVR","  AAL110","  AAL111",
                    "  AAL150","  AAL151","  AAL208","  AAL209","  ACA035",
                    "  ACA036","  ACA037","  ACA038","  ACA824","  ACA825",
                    "  ACA832","  ACA833","  ACA836","  ACA837","  ACA840",
                    "  ACA844","  ACA846","  ACA847","  ACA850","  ACA851",
                    "  ACA854","  ACA856","  ACA857","  ACA858","  ACA859",
                    "  ACA864","  ACA868","  ACA869","  ACA874","  ACA875",
                    "  ACA876","  ACA877","  ACA878","  ACA879","  ACA880",
                    "  ACA881","  ACA882","  ACA883","  ACA890","  ACA891",
                    "  ACA893","  ACA894","  ACA895","  ACA896","  ADH...",
                    "  AEA041","  AEA042","  AEA175","  AEI...","  AFR009",
                    "  AFR348","  AFR349","  AFR377","  AFR378","  AFR422",
                    "  AFR429","  AFR474","  AFR475","  AIC171","  AIC172",
                    "  AIC933","  AIS...","  AMX001","  AMX003","  AMX004",
                    "  AMX006","  AMX007","  AMX008","  AMX025","  AMX026",
                    "  ANZ175","  ANZ176","  ANZ284","  ANZ288","  ANZ289",
                    "  ANZ295","  ANZ296","  AUT...","  AVA120","  AVA121",
                    "  AVE...","  BAF...","  BAH...","  BAL...","  BAW102",
                    "  BAW185","  BAW188","  BAW189","  BAW1YC","  BAW222",
                    "  BAW223","  BAW224","  BAW225","  BAW22B","  BAW22C",
                    "  BAW231","  BAW241","  BAW242","  BAW243","  BAW248",
                    "  BAW249","  BAW26E","  BAW279","  BAW280","  BAW281",
                    "  BAW293","  BAW5CA","  BAW6NC","  BAW81V","  BAW89P",
                    "  BBR...","  BMW...","  BOS...","  BPA...","  BSK...",
                    "  BVR...","  BWA...","  CAJ...","  CAO...","  CCA783",
                    "  CCA784","  CCA907","  CGD...","  CMB...","  CNC...",
                    "  CSA...","  CSD...","  CSN305","  CSN306","  CTM...",
                    "  CUB...","  DCS...","  EJM...","  ELY002","  ELY006",
                    "  ELY007","  ELY008","  ELY018","  ELY025","  ELY026",
                    "  ELY027","  ELY028","  ETD19G","  ETD97G","  ETH500",
                    "  ETH501","  ETH502","  ETH503","  ETH504","  ETH505")
   then fail(); endif;

   if   VARIAB in ( u, v )   
   and  STATID in ( "  ETH506","  ETH507","  ETH510","  ETH511","  EU5318",
                    "  EU8000","  GES...","  GLO...","  HL....","  HL7402",
                    "  HL7460","  HL7461","  HL7704","  HL7705","  HL7707",
                    "  HL7717","  HL7718","  HL7719","  HZM...","  ICE...",
                    "  ICL...","  JAF...","  JAS...","  KAI...","  KLM17K",
                    "  KLM254","  KLM282","  KLM29E","  KLM33Z","  KLM623",
                    "  KLM641","  KLM642","  KLM643","  KLM644","  KLM646",
                    "  KLM655","  KLM656","  KLM661","  KLM678","  KLM695",
                    "  KLM696","  KLM705","  KLM706","  KLM749","  KLM759",
                    "  KLM76U","  KLM95R","  LAN704","  LAN705","  LAN800",
                    "  LAN801","  LAN804","  LAN805","  LAN833","  LAN836",
                    "  LAP...","  LN....","  LXJ...","  LXR...","  MAU...",
                    "  MBL...","  MEJ...","  MMO...","  MMZ...","  MON...",
                    "  MPH...","  MYT...","  N100QS","  N104QS","  N113QS",
                    "  N114QS","  N142QS","  N143QS","  N145QS","  N147QS",
                    "  N150QS","  N160QS","  N280GU","  N2900D","  N375WB",
                    "  N588MM","  N625SC","  N683GA","  N700BX","  N700GX",
                    "  N815PA","  N878SC","  N904DS","  N918TB","  N980GG",
                    "  NAX...","  NJE...","  NOS...","  NRS13E","  NRS15Z",
                    "  NRS17F","  NRS4BX","  NRS5PY","  NRS6YA","  OEI...",
                    "  PAQ...","  PG0008","  PIA...","  PIR...","  RAM212",
                    "  RAM213","  RAM214","  RAM215","  RJA261","  RJA262",
                    "  RJA264","  RON...","  ROY...","  SAA...","  SDM...",
                    "  SER...","  SEU...","  SHE...","  SND...","  TFL317",
                    "  TFL318","  TFL338","  THA491","  THA492","  THT101",
                    "  TMN...","  TRE...","  TVS...","  TWY...","  UAL100",
                    "  UAL101","  UAL115","  UAL194","  UAL839","  UAL842",
                    "  UAL863","  UAL870","  UAL914","  UAL915","  UAL919",
                    "  UAL923","  UAL924","  UAL926","  UAL935","  UAL954",
                    "  UAL990","  VCV...","  VHE...","  VIR10K","  VIR11B",
                    "  VIR12E","  VIR141","  VIR142","  VIR154","  VIR19Z",
                    "  VIR20V","  VIR23J","  VIR24M","  VIR41R","  VIR42X",
                    "  VIR45W","  VIR46Z","  VJT...","  VKG...","  VMP932",
                    "  VMP944","  VPC...","  VQB...","  VRG...","  WCP...",
                    "  XAF..."," ADH...."," AEI...."," AIS...."," AUT....",
                    " AVE...."," BAF...."," BAH...."," BAL...."," BBR....",
                    " BMW...."," BOS...."," BPA...."," BSK...."," BVR....",
                    " BWA...."," CAJ...."," CAO...."," CES...."," CGD....",
                    " CMB...."," CNC...."," CNF...."," CSA...."," CSD....",
                    " CSN...."," CTM...."," CUB...."," DCS...."," EJM....")
   then fail(); endif;

   if   VARIAB in ( u, v )   
   and  STATID in ( " GES...."," GLO...."," HL....."," HZM...."," ICE....",
                    " ICL...."," JAF...."," JAS...."," KAI...."," LAP....",
                    " LN....."," LXJ...."," LXR...."," MAU...."," MBL....",
                    " MEJ...."," MMO...."," MMZ...."," MON...."," MPH....",
                    " MYT...."," NAX7002"," NAX7006"," NAX7012"," NAX7021",
                    " NAX7022"," NAX7076"," NAX7080"," NAX7098"," NAX7109",
                    " NAX7110"," NAX7114"," NAX7149"," NAX7150"," NAX7196",
                    " NAX7197"," NAX7700"," NAX7701"," NAX7742"," NJE....",
                    " NOS...."," NRS7013"," NRS7014"," NRS7015"," NRS7016",
                    " NRS7046"," NRS7057"," NRS7058"," NRS7074"," NRS7093",
                    " NRS7094"," NRS7095"," NRS7096"," NRS7108"," NRS7132",
                    " NRS7147"," NRS7148"," NRS7151"," NRS7152"," NRS7171",
                    " NRS7172"," NRS7181"," NRS7182"," NRS7505"," NRS7506",
                    " OEI...."," PAL...."," PAQ...."," PIA...."," PIR....",
                    " RON...."," ROY...."," SAA...."," SDM...."," SER....",
                    " SEU...."," SHE...."," SND...."," THT101A"," THT102B",
                    " TMN...."," TRE...."," TVS...."," TWY...."," VCV....",
                    " VDA...."," VHE...."," VIR106F"," VJT...."," VKG....",
                    " VPC...."," VQB...."," VRG...."," WCP...."," WJA1853",
                    " WJA1863"," WJA1865"," WJA1874"," WJA1875"," XAF....",
                    "01CGITRA","025LEQBA","03PJXUBA","042J3GBA","04QZ1SRA",
                    "05URYCJA","0C0SBZJA","0CO0I4RA","0DIBA0BA","0DS0KAZA",
                    "0EF0NCBA","0FGXR4BA","0FMIQDZA","0GGL3QZA","0JRW4BRA",
                    "0KJ0MMRA","0LVTSQBA","0MTHGEZA","0N413JRA","0NRTSKZA",
                    "0OEUILJA","0QMKIGJA","0SQSTWRA","0U2IJJBA","0ULLFVRA",
                    "0VOJMVJA","0Z2GRYZA","0ZZKG5ZA","11V1DVBA","12JWUWJA",
                    "12KEILJA","134ICNZA","13BYW5ZA","13TKKLZA","14B1EWJA",
                    "14JIMEBA","152IERBA","1AQICMZA","1B2J5RZA","1DEIHJBA",
                    "1ENJ35RA","1FDI0NZA","1FXE5DZA","1H5ZJBRA","1JI1NGBA",
                    "1NISBMJA","1NJ130BA","1OBWRFJA","1OXRP1ZA","1PKIEPBA",
                    "1QMYCYRA","1UO13QZA","1UVKIGJA","1V1YQCRA","1VAXAEZA",
                    "1WBJ1HRA","1XIIF2RA","1YFIJPJA","20BTB3ZA","20IYN2ZA",
                    "23SZA1BA","2BZYB0BA","2CGXUXJA","2DGLDIZA","2E1ICWRA",
                    "2H2LEQRA","2LILFVJA","2OYJREBA","2P5Y1CJA","2QOYCMZA",
                    "2SJCEXBA","2SN1J0JA","2THCO0JA","2UKTA2BA","2V21KUBA",
                    "2VEU5JRA","2Z3YXTJA","30UL10JA","3B1IB3JA","3FVYF2JA",
                    "3G3XR5JA","3H01EWZA","3IEIVKBA","3LM1CIBA","3M2LJQZA",
                    "3N5BFFBA","3NDUTARA","3NLYERRA","3OGKLTZA","3QNX41RA",
                    "3RBE4SZA","3RPZJ0ZA","3S20GMRA","3SLTTPZA","3SX11JJA",
                    "3TAJV3JA","3TQEILZA","3TQZROJA","3VVJM4BA","3XPFSLRA")
   then fail(); endif;

   if   VARIAB in ( u, v )   
   and  STATID in ( "3YKHGEZA","3YQUDQRA","41WI3FRA","424EJ3BA","44C0KKRA",
                    "44IXGEJA","45TL3RZA","4B1SV4JA","4CV1EPRA","4DY0JNZA",
                    "4GQIJRBA","4ICIELZA","4LMY3AZA","4MVHHLRA","4RYAPWRA",
                    "4VJJ0LBA","4WUI11RA","50TW5NZA","522E1PBA","52XIEWBA",
                    "54DZHIZA","54SH4YJA","5B5F5EBA","5BJDERJA","5CQW2IBA",
                    "5HUK1FBA","5IWCO3ZA","5KBE0LRA","5KZHGEJA","5L3GKQRA",
                    "5LKL3RZA","5RGKX2BA","5STICMJA","5UYIVDBA","5WP1A5JA",
                    "5Y22YEBA","A0RIELZA","A0W01LJA","A2NRWBBA","A2PYCKZA",
                    "A3SKLBRA","AANSPNRA","AAZIEPBA","ABZWBCZA","AER.....",
                    "AHTAOZBA","AIZU0JBA","AJAEILJA","AJSZULJA","AKFIBYZA",
                    "AKK1N0ZA","AMJYFRZA","ANE1EQBA","ANMKBNBA","AOBZJZBA",
                    "AQ5IERBA","AS3UMSZA","ASFYGXZA","ATD0M4JA","ATLYHQJA",
                    "B0NCO3ZA","B1J0DSZA","BA0JNKBA","BISTZCRA","BK1KQMJA",
                    "BKJ2UKZA","BKMLDNBA","BL0DTWZA","BM0YNNJA","BN4FHVZA",
                    "BN4YQQRA","BOQYGMZA","BOZEILJA","BPZEDQRA","BRDFR4JA",
                    "BREZHUJA","BRNUU1BA","BRXFI2BA","BSCFGHBA","BTSX1DZA",
                    "BUN11VBA","BX10C4BA","BYDKJNZA","BZ0XGEJA","BZLSFFJA",
                    "C03XONRA","C2WKHYRA","C3QDEEBA","C5AKHWBA","C5M13RZA",
                    "CA0UDQBA","CAEL3RZA","CEILHOJA","CFESSOJA","CH4BOZZA",
                    "CHF1COBA","CIFKVHZA","CJSYELJA","CKEEBURA","CKFZ45BA",
                    "CKHSYBBA","CMJMNEZA","CMTYQYZA","COMCBZBA","COYIDHJA",
                    "CPJRPIBA","CPT1FRZA","CQ4YCNJA","CSGZRKBA","CUN0HKRA",
                    "CUZQPNJA","CVR0QUZA","CWWWAIBA","D4T1QCBA","D4WXUJBA",
                    "D5WZI1RA","DA5UN3RA","DBGIEXRA","DCP1VABA","DEBXGERA",
                    "DEMDELZA","DEPY3YRA","DFD04KJA","DG013RJA","DG1JAZJA",
                    "DIJX1DJA","DKR0OPBA","DMHLNOJA","DQZZ0QBA","DS2DYGZA",
                    "DSFV40BA","DX3SVTJA","DXP1ABZA","E0TY5LZA","E2TDFEJA",
                    "E3FL3ERA","E3JGN1JA","E4HTTKZA","E4OIFRJA","EDUQPWBA",
                    "EE20NAZA","EGOZLAJA","EGUJ4NZA","EHDRETBA","EIU10YBA",
                    "EJQKQFBA","ENLXGEJA","ENVEDQBA","EPSEILRA","ES0YENZA",
                    "ESXCSSBA","EU5TYFRA","EVSL3RJA","EZNIKERA","F30UILRA",
                    "F5VLEWRA","FAKJG2RA","FG5IQ1RA","FINKJVZA","FKTTWDJA",
                    "FM22KQRA","FNQX4QZA","FRAIFERA","FRZK2TBA","FTRH1JZA",
                    "FWBDTWJA","FXBLCDJA","FYLK4ABA","FZ0IJWJA","FZPLDOZA",
                    "G0Q0Q5ZA","G3FKNZJA","G5BICKRA","GB0JDVRA","GCAYJZZA",
                    "GD4E4BJA","GD50IGBA","GEDSESRA","GG4IRSJA","GGWL3RJA",
                    "GLQJD0JA","GNLSYCJA","GOKY1LZA","GOPE5MZA","GPPID3BA",
                    "GQBUILBA","GQW1EWBA","GRBUC5ZA","GRZL1TRA","GS3XVAJA",
                    "GURICNJA","GXLV1EJA","GXYV5NJA","GY0KM3BA","GY4IDLZA",
                    "GYOTA4ZA","GYSYHQBA","GYY1ENZA","H1LIFAZA","H5DUOOJA")
   then fail(); endif;

   if   VARIAB in ( u, v )   
   and  STATID in ( "HCNJRBJA","HIDZNGRA","HKMZCQBA","HLXIB4ZA","HMC1CDRA",
                    "HOKDESZA","HP0ZMDRA","HQDIHFBA","HQMLFRJA","HTVIEXBA",
                    "HWSRYFJA","HXVCTJZA","HY0LFERA","I0X2MLBA","I4DYK4RA",
                    "IEIUIEJA","IEYF5URA","IF4YEJJA","IHOICOZA","IIJBYGJA",
                    "IJZZGXBA","IMDY5LJA","IPL1CMBA","IRAIICJA","IRGSB3JA",
                    "IUTLESBA","IWE0GWZA","IXCYFGJA","IY5ZJDRA","IYFLFXRA",
                    "IZ2YFTZA","IZ3ZNQRA","J0110GBA","J0GYCVBA","J1CSZFZA",
                    "J1EYQLBA","J1OJGWBA","J1QUOUJA","J2BL3LBA","J3CTTLBA",
                    "J3LI5KBA","J4RYCOJA","J54Y2HZA","JAIMLCBA","JB3DO0BA",
                    "JD51FSZA","JER1FLJA","JKSICQJA","JMTL3SZA","JNW13SJA",
                    "JR2XLNJA","JTYUC5BA","JUEBTRRA","JVO10OZA","JXFEIFRA",
                    "JYC13SZA","JZH13SJA","JZRZAMBA","K0GMVHJA","K5DL3SRA",
                    "KAHW3XJA","KC1Y23RA","KCWEIERA","KDWEQ5BA","KDZZ4BZA",
                    "KGI1EQZA","KGPIX2JA","KHITY2RA","KHSJNZZA","KJ3AOZZA",
                    "KJTLQGJA","KL5YFTJA","KMRYFGRA","KOGI31ZA","KQPMUSZA",
                    "KRVY0FRA","KYUGLLJA","L2XDXKBA","LANYB5BA","LAW1JBRA",
                    "LBCLHTJA","LE5CTRJA","LEBYW1BA","LF4YWYZA","LFDDFTZA",
                    "LGHEIERA","LIAYNGJA","LIFMAAZA","LJKI0QRA","LLCY2EBA",
                    "LLEZRNRA","LLIK4QBA","LLSL3SRA","LNWICORA","LO1HMEZA",
                    "LQ4UIERA","LRUXGGRA","LZZDFGZA","M0KRYGRA","M1213SRA",
                    "M1ZYEQJA","M2FYEJRA","M5LL1SRA","MCZDSIRA","MD5EAARA",
                    "MDHGQ3JA","MDJTXKRA","MEJ0IEBA","MF5KIYJA","MFMUG3ZA",
                    "MFYTPUBA","MGO2R5JA","MLJJV5RA","MMFZPJZA","MNERZMRQ",
                    "MNERZMSA","MNERZMSQ","MNERZMTA","MNERZMTQ","MNERZMUA",
                    "MNERZMUQ","MNERZMVA","MNERZMVQ","MPLDPNBA","MQUKIEBA",
                    "MQWTPURA","MRGDEQZA","MTLYNMBA","MTVHLKRA","MTXYFVZA",
                    "MZNFR1RA","MZNUC3ZA","N0CLFSJA","N4I13SJA","N50KMEBA",
                    "N51WKOBA","N5N13SRA","NAFL3SRA","NCHHGGJA","NDWJ4KRA",
                    "NF3K0KJA","NHBCSNZA","NIFUA5JA","NKEICOJA","NMJK5GBA",
                    "NMUYU4JA","NNK00YJA","NP0CVYZA","NPSVRFJA","NQAMGYZA",
                    "NQPCSPBA","NSOLHLJA","NTNICIRA","NTQKG1BA","NVTCZCJA",
                    "NWWLFLRA","O1L0VZBA","O3DJ3YZA","O4WIFGBA","O5AKMYJA",
                    "OAEAYFZA","OAJ0DRJA","OBNWPSBA","OBT0QPJA","OCXKILZA",
                    "OE4IEQRA","OFFXGGRA","OG405OJA","OHR03IRA","OJ013SRA",
                    "OJRK5OJA","ONIVR1BA","OO4YCORA","ORB1DKBA","OTFKBNJA",
                    "OVWCQHBQ","OVWCQHEA","OVWCQHFA","OW5Z04BA","OZCZ0NBA",
                    "OZJIGDZA","OZOW5DJA","OZURTLRA","OZV1FVZA","P0RTP1JA",
                    "P2ARTLJA","P2YYMEJA","P31FRYJA","P3NJG5JA","PB1JR3JA",
                    "PB21SLZA","PC3YKXRA","PEKVN4ZA","PFNLFLBA","PGAYEWZA",
                    "PH0WUWZA","PHX132RA","PIKRV4RA","PIOYCIBA","PJQZI4BA")
   then fail(); endif;

   if   VARIAB in ( u, v )   
   and  STATID in ( "PK1WH1RA","PNL13SRA","PNZL4OZA","PPJJLPJA","PPSAPQJA",
                    "PQ5TZCZA","PR1TTVZA","PRDLDNJA","PTJ2MVRA","PTLHBOZA",
                    "PUBVNBZA","PUFINURA","PV4U1WZA","PVGYMDZA","PVUUIEBA",
                    "PWGYF2ZA","Q1HDFYIQ","Q1HDFYJQ","Q1ICSJBA","Q2J1ROJA",
                    "Q44ICUJA","Q54YFRBA","QBHKMBBA","QHFDERBA","QN3FJZBA",
                    "QNVIIBRA","QPAUGSRA","QQKJPLJA","QROW0NBA","QT4AOIRA",
                    "QTPEMLBA","QVNL3RRA","QWFYQDZA","QWTUIJZA","QYEK32ZA",
                    "R0XIOKZA","R1ZJH2ZA","R2WH44JA","R2YY1YRA","R3ZDESJA",
                    "RAHINPRA","RAZZMCRA","RB2L3RRA","RCKUIJZA","RD3EGZBA",
                    "RGFKCYBA","RJRAYBRA","RKTRTJBA","RLRDO5RA","RLYKQ4RA",
                    "RM1RSWJA","RSLICNRA","RT4JHOZA","RYCCO1BA","RYQYFLZA",
                    "RYZVAMJA","S0JIESBA","S2AJLJZA","S3I1CMRA","S5TJ0KRA",
                    "SBFTZDBA","SDP2UEBA","SJKRTPRA","SMUIN5JA","SOWYRQBA",
                    "SP0DTRBA","SQYDTNJA","SRAHMGBA","SSHIFXRA","STFJR0ZA",
                    "STX13RBA","SV40ADJA","SX5LOQBA","T2GKVZZA","T3HYBZBA",
                    "T3KLDKZA","T4VL3SZA","T5CUIEZA","T5KIJMBA","T5XBO5JA",
                    "TDQRYARA","TFQAYBFA","TGK0IFZA","THI0M1ZA","THMTFXJA",
                    "TKMDY4RA","TKNCSWZA","TKTYFLJA","TOZIGSRA","TR21FRBA",
                    "TR3BSNJA","TUKJ51ZA","TW1YFARA","TXQL3RBA","U2VTZDBA",
                    "U4DI1SZA","U4GMVGBA","U5P0HUJA","UAEIFXJA","UBU13RRA",
                    "UCN1EUZA","UDGEC5JA","UEG11EZA","UEYEQGJA","UFZ1I5ZA",
                    "UGSYCNRA","UK11ENJA","UKUGD2RA","ULEEAHRA","UMLWKIRA",
                    "UMV0J5RA","UR2I3IZA","UTQICNBA","UXH1MHZA","V2UDEXRA",
                    "VAYCOOBA","VDIBEWZA","VE500QRA","VE5EIJZA","VEBG3RZA",
                    "VEYYFAJA","VGAW40RA","VGUVHDZA","VHA0GJJA","VIWYEVZA",
                    "VJBLFEBA","VM01RHBA","VMUIZ4BA","VMWSTJJA","VNWI3GJA",
                    "VOEYBZRA","VPILMSZA","VQHJNZJA","VQNZRURA","VRECYFZA",
                    "VSCYZ5RA","VTQDWMBA","VXW0GRJA","W0VDZBJA","W11YHNJA",
                    "W1S0IERA","W2NYUBBA","W34L3SJA","W3DK3ORA","WAY0ONRA",
                    "WDE1QKRA","WDJSMTVA","WEF012ZA","WHZBFCRA","WITICOZA",
                    "WIUBPKJA","WKPIFYBA","WN5UC5RA","WPASEEZA","WPII34BA",
                    "WSDQOORA","WV3EMVRA","WYLXHMRA","WYUJ0UZA","WYVV44ZA",
                    "WZVZGPBA","X02MKNJA","X0MCSWRA","X2X02LZA","X3RYN1JA",
                    "XBLEC5RA","XCCV0XBA","XCGI5AJA","XEAFKMZA","XIFGRBBA",
                    "XIYX0QZA","XJ1UIEZA","XK1I0QZA","XKDBO5ZA","XLOJMLZA",
                    "XMCYCOZA","XNJCPKZA","XV0IB4BA","XXEJQCBA","XY0U3TBA",
                    "XYJYJ5JA","Y2AZDSJA","Y3ITZHJA","Y3TIEKZA","Y4OK1BZA",
                    "Y5FYCOBA","Y5LFKQBA","YAT13TBA","YDCSFCJA","YGSU0YBA",
                    "YHHJNAJA","YHMF0IBA","YHQFLKJA","YMGTTVRA","YP3APQBA",
                    "YRM0ILJA","YRX03AJA","YS5K0UZA","YTSKW5JA","YTSSPWBA")
   then fail(); endif;

   if   VARIAB in ( u, v )   
   and  STATID in ( "YX5EILZA","YXQHGGBA","Z5OI4QRA","ZAQ13SBA","ZBCSO5RA",
                    "ZCOURBBA","ZDXXGGBA","ZHWIG1RA","ZIFZUHRA","ZMXCFCBA",
                    "ZOXEH2BA","ZTEIN5RA")
   then fail(); endif;

# blacklisting aircraft reports with empty identifiers
   if   VARIAB in ( t, u, v)
   and  STATID in ("        ")
   then fail(); endif;
   
   if   VARIAB in ( t, u, v)
   and ( PRESS >= 700 )
   and  STATID in ( "0VVVD5ZA","1ILVD5JA","2Q5VGABA","2TEFD5ZA","320VD5JA",
                    "3XOFD5JA","4S1FGCJA","4TOVGCJA","5H4VD5JA","5TPVD5JA",
                    "5V0FGCJA","5WKVGCJA","5XXVGCJA","ATRFD5ZA","BBLFGCZA",
                    "CGWVGCZA","CSHVGCZA","CTUFGCJA","CYDVGCRA","CZAFGCRA",
                    "D4CVGCRA","DX4FGCRA","DXFFGCJA","EBDVGCZA","EIQFGCJA",
                    "FFZVGCJA","FG4FGCZA","FMBFGCJA","FMKFGCJA","FSPFGCZA",
                    "FTYVGCJA","HB2VGCJA","HI1VGCRA","HKIVGCRA","I0ZVGAZA",
                    "IUPVGARA","IUXVGAJA","JAFVGAJA","KG0FGABA","KJ4FGAJA",
                    "KQYVGARA","KR3VGABA","LNPFGAJA","LUJVGARA","LXHVGABA",
                    "MBVFGARA","MCOVGARA","NERFGARA","NGXVGARA","NLSVGAJA",
                    "NSQFGARA","OUFFGARA","P52VGARA","PBTFGABA","QBSFGCJA",
                    "QJIVGCBA","QKUFGCBA","RMGVGCRA","RNRVGCBA","RZEFGCBA",
                    "RZLVGCBA","S34VGAZA","SABVGAZA","TKCFGCBA","TL2FGAZA",
                    "TLHFGAZA","U0MVGCBA","UHYFGCRA","UTJFGCRA","UZXFGAZA",
                    "V3GVGAZA","V4VVGCBA","VXQVGCRA","WIKVGCBA","WQNFGAJA",
                    "WSGFGAJA","XMTVGCBA","XUUVGAJA","XZRFGAZA","YC1VGABA",
                    "YINVD5ZA","ZTIVD5ZA")
   then fail(); endif;

   if   VARIAB in ( t )
   and ( PRESS >= 700 )
   and  STATID in ("  MX0013")
   then fail(); endif;   

   if   VARIAB in ( t )
   and ( PRESS <= 400 )
   and  STATID in ("NA4J0XBA")
   then fail(); endif;      
   
   if   VARIAB in ( rh, q)
   and  STATID in ( "1PJUNVJA","1VAENVRA","3FVENVRA","5WKVGCJA","CA0WUWBA",
                    "CGWVGCZA","CSHVGCZA","E1THL5JA","EPKHL5JA","JAFVGAJA",
                    "LNPFGAJA","LVQUOGRA","M2YEOFBA","  MX0013","  MX0031",
                    "OKLWU1ZA","SYVGUURA","SZ2UNXRA","TJ3UOFBA","TKCFGCBA",
                    "U0MVGCBA","U4XUNWJA","UZXFGAZA","Z3NGU1JA","ZGUUOGRA")
   then fail(); endif;


return; endif;

!######################################################################
! Monthly blacklisting for BUOY only -------------------------------- 
!######################################################################
if ( OBSTYP = dribu ) then
   ! Use BUFR BUOY data now: CODTYPs 188 (moored) and 189 (drifting)
   ! BUFR BUOY uses 7-digit ids so some entries below duplicated
   ! Ie "   23003" is the same buoy as " 2300003"

   ! Don't use wind from drifting buoys
   if VARIAB in ( u10m, v10m ) and CODTYP in (189) then fail(CONSTANT); endif;

   ! Temporary rejection of NOAA moored buoys in BUFR
   if CODTYP in (188) 
   and  ( LAT > 20 )   
   and  STATID in ( "   4...."," 4......","   5...."," 5......" )
   then fail(CONSTANT); endif;

   if CODTYP in (188) 
   and  STATID in ( " 4100041"," 4100053"," 4100056"," 4200057"," 4200060",
                    " 4200085"," 5100002"," 5100003"," 5100004")
   then fail(CONSTANT); endif;

   
   
   if   VARIAB in ( u10m, v10m )
   and  STATID in ( "   23451","   31053","   31374","   32320","   41590",
                    "   13009","   21525","   21530","   21952"," 2300003",
                    "   23003","   23451"," 3100053"," 3100374","   31053",
                    "   31374"," 3200320","   32320"," 4100139"," 5100016",
                    " 5100303"," 5100310","   51016","   51303"," 6100002",
                    " 6200191")
   then fail(); endif;


   if   VARIAB in ( z, ps )
   and  STATID in ( 
                    "   21965","   26545","   32542","   33884","   33885",
                    " 1400932"," 1501511"," 1501513"," 1501517","   15603",
                    " 1601518"," 1700652"," 1701548"," 1701555","   17652",
                    " 2100229","   21926","   21965"," 2301560","   23091",
                    " 3100231"," 3101537"," 3101538"," 3101544"," 3101545",
                    "   32542"," 3301507"," 3301530","   33884","   33886",
                    "   33906"," 4601592"," 4700540"," 4701658"," 4701674",
                    "   47540"," 4800769"," 4800770"," 4801622"," 4801626",
                    " 4801637"," 4801711"," 4802004"," 4802006"," 4802012",
                    " 4802502","   48769","   48770"," 5401539"," 5401597",
                    " 5401623"," 5500935"," 5600942","   56525","   56942",
                    " 6203527"," 7101508","   71610","   71615","   71623",
                    " 1501580"," 1701545"," 1701552"," 4401807"," 4801617",
                    " 7401503"," 1501515"," 1701509"," 1701543"," 2101540",
                    " 4301559"," 4401804"," 4401807"," 4801625"," 4801628",
                    " 7401503"," 1701519"," 1701524"," 2101521"," 2101525",
                    " 2101588"," 3101535"," 3101536"," 3101548"," 4301562",
                    " 4601585"," 4601633"," 4601665"," 4802000"," 5401552",
                    " 1601514"," 5401636"," 6200083"," 7101501"," 7101509",
                    " 7401506")
   then fail(); endif;

return; endif;


!######################################################################
! Monthly blacklisting for TEMPs only ---------------------------------
!######################################################################

if ( OBSTYP = temp ) then

  ! Omit BUFR TEMP DROP for now
  if CODTYP in (230) then fail(CONSTANT); endif;

  ! BUFR TEMP whitelist
  if CODTYP in (109) then
    ! Allow selected land BTEMs

   if STATID notin ("   01...","   02...","   03...","   04...","   06...",
                    "   07...","   08...","   10...","   11...","   12...",
                    "   13...","   14...","   15...","   16...","   17...",
                    "   33008","   37789","   40179","   40186","   43599",
                    "   45004","   47...","   60018","   61901","   61904",
                    "   61980","   61998","   67083","   68263","   68424",
                    "   68442","   68512","   68538","   68592","   68816",
                    "   68842","   70026","   70133","   70200","   70219",
                    "   70231","   70261","   703..","   71...","   72201",
                    "   72206","   72208","   7221.","   7223.","   7224.",
                    "   72250","   72251","   7226.","   72274","   72293",
                    "   72317","   72327","   72340","   7236.","   72376",
                    "   72388","   72426","   72440","   72451","   72476",
                    "   72489","   72493","   72501","   72518","   7252.",
                    "   72551","   72558","   72562","   72572","   72582",
                    "   72597","   7263.","   7264.","   72659","   72662",
                    "   72672","   72681","   72694","   727..","   73033",
                    "   74389","   74494","   74560","   76612","   76679",
                    "   76692","   76743","   76805","   76903","   78897",
                    "   78954","   81405","   85...","   88889","   89002",
                    "   89022","   89062","   89564","   89571","   89611",
                    "   89642","   89859","   91212","   91285","   91592",
                    "   91765","   91925","   91938","   91948","   91958",
                    "   93...","   94...","   95527","   96996","   48698",
                    "   87...","   22008","   26038","   27713","   33041",
                    "   60096","   60155","   76225","   76458","   76526",
                    "   89625","   89662","   91643" )

    
     then fail(CONSTANT); endif;

     if STATID in ( "   06060","   06458","   17196","   17351",
                    "   47122","   47158","   47580","   47681")
     then fail(); endif;

   endif;

   if STATID in ( "   03810","   56046","   72291","   61660","   71126") ! 71126 is an experimental station hence blacklisted
   then fail(); endif;

    if STATID in ( "   61442","   64400","   64458","   65503" )
    and PRESS in ( 775, 600 )
    then fail(); endif;   
   
!  u,v

   if   VARIAB in ( u, v )
   and ( PRESS <= 30 )
   and  STATID = "   56651"
   then fail(); endif;

   if   VARIAB in ( u, v )
   and  STATID in ( "   47101" )
                                 
   then fail(); endif;
   
   if   VARIAB in ( u, v )
   and ( PRESS <= 10 )
   and  STATID = "   68424"
   then fail(); endif;

   if   VARIAB in ( u, v )
   and ( PRESS > 850 )
   and  STATID in (" YLV96WM")
   then fail(); endif;


   if   VARIAB in ( u, v )
   and ( 400 < PRESS < 700 )
   and  STATID in ("   42701")
   then fail(); endif;   


   if   VARIAB in ( u, v )
   and PRESS in ( 900, 800, 600 )
   and STATID in ( "   42...","   43...")
   then fail(); endif;     
   
! z,t,q

   if   VARIAB in ( z, t, q )
   and ( PRESS <= 100 )
   and  STATID in ( "   51243","   56651" )
   then fail(); endif;


! z,t 

   if   VARIAB in ( z, t)
   and  STATID in ( "   03023","   94750")
   then fail(); endif;

   if   VARIAB in ( z, t)
   and ( PRESS >= 925 )
   and  STATID in ("   30935")
   then fail(); endif;

   if   VARIAB in ( z, t)
   and ( PRESS <= 700 )
   and  STATID in ("   38064")
   then fail(); endif;

   if   VARIAB in ( z, t)
   and ( PRESS <= 400 )
   and  STATID in ("   27594")
   then fail(); endif;


! t

   if   VARIAB in (t)
   and ( PRESS <= 100 )
   and  STATID in ( "   42361","   42492","   42667","   43128","   43333")
   then fail(); endif;

   
!  All 12 UTC z, t

   if   VARIAB in ( z, t)
   and ( 90000 <= TIME < 150000 )
   and ( 30 >= PRESS >= 0 )
   and  STATID = "   56964"
   then fail(); endif;

   if   VARIAB in ( z, t)
   and ( PRESS < 50 )
   and ( 90000 <= TIME < 150000 )
   and  STATID in ("   25703")
   then fail(); endif;


   if   VARIAB in ( z, t)
   and ( 90000 <= TIME < 150000 )
   and ( 400 >= PRESS >= 0 )
   and   STATID in ("   33393","   33837")
   then fail(); endif;

   if   VARIAB in ( z, t)
   and ( 90000 <= TIME < 150000 )
   and ( PRESS >= 850 )
   and  STATID in ("   85442")
   then fail(); endif;

   if   VARIAB in ( z, t)
   and ( 90000 <= TIME < 150000 )
   and  STATID in ( "   06011","   37789")
   then fail(); endif;


!  All 00 UTC z, t

   if   VARIAB in ( z, t)
   and ( TIME >= 210000 or TIME < 030000 )
   and ( 70 >= PRESS >= 0 )
   and  STATID = "   56964"
   then fail(); endif;

   if   VARIAB in ( z, t)
   and ( 150 >= PRESS >= 0 )
   and ( TIME >= 210000 or TIME < 030000 )
   and  STATID = "   40809"
   then fail(); endif;



!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!           TEMP HUMIDITY
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   if   VARIAB in ( td, rh, q )
   and  STATID in ( "   34882","   37011","   38064","   41923",
                    "   42299","   42724","   89592")
   then fail(); endif;

return; endif;


!######################################################################
! Monthly blacklisting for PILOTs only --------------------------------
!######################################################################

if ( OBSTYP = pilot ) then

! BUFR PILOT whitelist
if CODTYP in (112,113) then 
! Allow selected land PILOTs

if STATID notin   ( "   17600","   17609","   40179","   67083","   68512",
                    "   71913","   82332","   82965","   83928","   94...")
then fail(CONSTANT); endif;
endif;

   if   VARIAB in ( u, v )
   and  STATID in ( "   40265","   41661","   41715","   41907",
                    "   41936","   41943","   41950","   61687",
                    "   94653","   42182")
   then fail(); endif;


   if   VARIAB in ( u, v )
   and ( 030000 <= TIME < 090000 )
   and  STATID = "   43128"
   then fail(); endif;


   if   VARIAB in ( u, v )
   and ( TIME >= 150000 or TIME <= 090000 )
   and  STATID = "   61442"
   then fail(); endif;

   if   VARIAB in ( u, v )
   and ( PRESS <= 10 )
   and  STATID in ("   68424","   68538")
   then fail(); endif;

      if   VARIAB in ( u, v )
   and ( PRESS <= 700 )
   and  STATID in ("   41859","   41977")
   then fail(); endif;
   
   if   VARIAB in ( u, v )
   and ( 1000 >= PRESS >= 900 )
   and  STATID = "   68906"
   then fail(); endif;
 

   if   VARIAB in ( u, v )
   and ( 90000 <= TIME < 150000 )
   and  STATID = "   94802"
   then fail(); endif;


!##########################################################
!   Begin lists of ALLOWED PROFILERS ---------------------
!##########################################################
! 1. EU and JAPAN
!##########################################################

if ( CODTYP = eu_profiler or CODTYP = jp_profiler ) then

  if VARIAB in ( u, v ) then
!===============================================
!   Not used below 925 hPa
!===============================================

 if ( PRESS > 925 )
 and  STATID notin ("   01079","   01405","   01498","   02043","   02775",
                    "   02870","   02918","   02933","   02941","   02954",
                    "   02975","   03018","   03019","   03020","   03086",
                    "   03375","   03591","   03675","   03807","   03859",
                    "   03897","   03918","   03962","   03969","   06260",
                    "   06348","   07145","   07182","   07223","   07336",
                    "   07626","   08308","   10135","   10169","   10266",
                    "   10339","   10392","   10394","   10410","   10440",
                    "   10488","   10605","   10629","   10780","   10832",
                    "   10950","   11406","   11480","   11509","   12331",
                    "   12374","   12579","   12985","   14280","   47945",
                    "   94238","   94288","   94346","   94352","   94653",
                    "   95207","   95729","   95759","   95966")

 then fail(); endif;
      
!===============================================
!   Layer 925 hPa
!===============================================

 if ( PRESS = 925 )
 and  STATID notin ("   01079","   01405","   01498","   02043","   02775",
                    "   02870","   02918","   02933","   02941","   02954",
                    "   02975","   02995","   03018","   03019","   03020",
                    "   03086","   03253","   03331","   03375","   03591",
                    "   03601","   03675","   03807","   03813","   03840",
                    "   03859","   03897","   03918","   03962","   03969",
                    "   06260","   06348","   06610","   06632","   07145",
                    "   07182","   07223","   07336","   07626","   08308",
                    "   10135","   10169","   10266","   10339","   10356",
                    "   10392","   10394","   10410","   10440","   10488",
                    "   10605","   10629","   10780","   10832","   10950",
                    "   11406","   11480","   11509","   12220","   12331",
                    "   12374","   12579","   12982","   12985","   14280",
                    "   47406","   47417","   47423","   47570","   47585",
                    "   47587","   47612","   47616","   47626","   47629",
                    "   47636","   47640","   47656","   47674","   47678",
                    "   47746","   47755","   47795","   47800","   47805",
                    "   47815","   47819","   47822","   47836","   47848",
                    "   47891","   47898","   47909","   47912","   47945",
                    "   94238","   94288","   94300","   94346","   94352",
                    "   94653","   94907","   94926","   95207","   95729",
                    "   95759","   95966")
      then fail(); endif;
      
!===============================================
!   Layer 925-850 hPa
!===============================================

 if ( 925 > PRESS >= 850 )
 and  STATID notin ("   01079","   01405","   02043","   02775","   02870",
                    "   02918","   02933","   02941","   02954","   02975",
                    "   02995","   03018","   03019","   03020","   03086",
                    "   03159","   03253","   03331","   03375","   03501",
                    "   03591","   03601","   03675","   03771","   03807",
                    "   03813","   03840","   03859","   03897","   03918",
                    "   03962","   06260","   06348","   06610","   06632",
                    "   07145","   07182","   07223","   07336","   07626",
                    "   10135","   10169","   10266","   10339","   10356",
                    "   10392","   10394","   10410","   10440","   10488",
                    "   10605","   10629","   10780","   10832","   10950",
                    "   11406","   11480","   11509","   12151","   12220",
                    "   12331","   12374","   12579","   12982","   12985",
                    "   14280","   47406","   47417","   47423","   47570",
                    "   47585","   47587","   47612","   47616","   47626",
                    "   47629","   47636","   47640","   47656","   47674",
                    "   47678","   47746","   47755","   47795","   47800",
                    "   47805","   47815","   47819","   47822","   47836",
                    "   47848","   47891","   47898","   47909","   47912",
                    "   47945","   94238","   94288","   94300","   94346",
                    "   94352","   94653","   94693","   94907","   94926",
                    "   95207","   95729","   95759","   95966")
 then fail(); endif;

!===============================================
!   Layer 850-700 hPa
!===============================================

 if ( 850 > PRESS > 700 )
 and  STATID notin ("   01079","   01247","   01405","   01498","   02043",
                    "   02775","   02840","   02870","   02918","   02925",
                    "   02933","   02941","   02954","   02975","   02995",
                    "   03018","   03019","   03020","   03086","   03159",
                    "   03203","   03253","   03331","   03375","   03501",
                    "   03591","   03601","   03675","   03754","   03771",
                    "   03807","   03813","   03840","   03842","   03859",
                    "   03897","   03918","   03962","   03969","   06234",
                    "   06260","   06348","   06610","   06620","   06632",
                    "   07145","   07182","   07223","   07336","   07453",
                    "   07626","   07650","   07658","   08019","   08081",
                    "   08550","   10132","   10135","   10169","   10204",
                    "   10266","   10339","   10356","   10392","   10394",
                    "   10410","   10440","   10488","   10605","   10629",
                    "   10678","   10780","   10832","   10873","   10950",
                    "   11406","   11480","   11509","   12151","   12220",
                    "   12331","   12374","   12514","   12568","   12579",
                    "   12843","   12892","   12921","   12982","   12985",
                    "   14280","   47406","   47417","   47423","   47570",
                    "   47585","   47587","   47590","   47612","   47616",
                    "   47626","   47629","   47636","   47640","   47656",
                    "   47663","   47674","   47678","   47746","   47755",
                    "   47795","   47800","   47805","   47815","   47819",
                    "   47822","   47836","   47848","   47891","   47893",
                    "   47898","   47909","   47912","   47945","   94238",
                    "   94288","   94300","   94346","   94352","   94653",
                    "   94693","   94907","   94926","   95207","   95729",
                    "   95759","   95966")
      then fail(); endif;
!===============================================
!   Layer 700-400 hPa
!===============================================

 if ( 400 < PRESS <= 700 )
 and  STATID notin ("   01018","   01042","   01079","   01104","   01206",
                    "   01247","   01405","   01438","   01498","   02043",
                    "   02775","   02840","   02870","   02918","   02925",
                    "   02933","   02941","   02954","   02975","   02995",
                    "   03019","   03020","   03159","   03203","   03253",
                    "   03331","   03375","   03501","   03591","   03601",
                    "   03675","   03754","   03771","   03807","   03813",
                    "   03840","   03842","   03859","   03897","   03918",
                    "   03962","   03969","   06234","   06260","   06348",
                    "   06610","   06620","   06632","   07145","   07182",
                    "   07223","   07336","   07453","   07626","   07629",
                    "   07650","   07658","   08019","   08081","   08489",
                    "   08550","   10132","   10135","   10169","   10204",
                    "   10266","   10339","   10356","   10392","   10394",
                    "   10410","   10440","   10488","   10557","   10629",
                    "   10678","   10832","   10873","   10950","   11480",
                    "   11509","   11718","   12151","   12220","   12331",
                    "   12374","   12514","   12544","   12568","   12579",
                    "   12843","   12892","   12921","   12982","   12985",
                    "   47406","   47417","   47423","   47570","   47585",
                    "   47587","   47590","   47612","   47616","   47626",
                    "   47629","   47636","   47640","   47656","   47663",
                    "   47674","   47678","   47746","   47755","   47795",
                    "   47800","   47805","   47815","   47819","   47822",
                    "   47836","   47848","   47891","   47893","   47898",
                    "   47909","   47912","   47945","   71847","   71995",
                    "   94238","   94288","   94300","   94346","   94352",
                    "   94653","   94693","   94907","   94926","   95207",
                    "   95729","   95759")
 then fail(); endif;
 
!===============================================
!   Layer 400-300 hPa
!===============================================

 if ( 300< PRESS <= 400 )
 and  STATID notin ("   01042","   01206","   01247","   01405","   01438",
                    "   01498","   02043","   02775","   02840","   02870",
                    "   02918","   02925","   02933","   02941","   02954",
                    "   02975","   03019","   03020","   03203","   03501",
                    "   03591","   03675","   03754","   03807","   03840",
                    "   03842","   03859","   03962","   06234","   06260",
                    "   06348","   06610","   06620","   06632","   07145",
                    "   07223","   07336","   07626","   07650","   07658",
                    "   08007","   08072","   08081","   08179","   08262",
                    "   08386","   08550","   08553","   10135","   10266",
                    "   10394","   10440","   10678","   11480","   12843",
                    "   12921","   12982","   47406","   47417","   47423",
                    "   47570","   47585","   47587","   47590","   47612",
                    "   47616","   47626","   47629","   47636","   47640",
                    "   47656","   47663","   47674","   47678","   47746",
                    "   47755","   47795","   47800","   47805","   47819",
                    "   47822","   47836","   47891","   47893","   47898",
                    "   47909","   47945","   71994","   94238","   94288",
                    "   94300","   94346","   94352","   94653","   94693",
                    "   95207","   95729")
 then fail(); endif;

!===============================================
!   Layer above 300 hPa
!===============================================

 if ( PRESS <= 300 )
 and  STATID notin ("   01042","   01206","   01405","   02043","   02840",
                    "   02870","   02918","   02925","   02933","   02941",
                    "   02954","   02975","   03019","   03020","   03203",
                    "   03501","   03591","   03675","   03754","   03807",
                    "   03840","   03842","   03859","   06234","   06260",
                    "   06348","   06620","   07145","   07223","   07336",
                    "   07626","   07650","   07658","   08179","   10135",
                    "   10266","   10394","   10678","   11480","   12843",
                    "   12921","   12982","   47406","   47423","   47570",
                    "   47640","   47891","   47909","   71994","   94238",
                    "   94346","   94352","   94653","   95207")
 then fail(); endif;

 endif;

return; endif;
!##########################################################
! 2. AM_PROFILERS
!##########################################################

  if ( CODTYP = am_profiler ) then

  if VARIAB in ( u, v ) then

!====================================================
!  List of PROFILERS used lower than 700 hPa (none)
!====================================================

     if ( PRESS > 700 ) 
      and  STATID notin ("   70268")
     then fail(); endif;
!====================================================
!  List of PROFILERS used between 400 and 700 hPa
!====================================================
 if ( 700 >= PRESS > 400 ) then

!  00/12 cycles

 if ( ( TIME >= 210000 or TIME < 030000 ) or ( 90000 <= TIME < 150000 ) )
 and  STATID notin ("   70268","   71847","   71873","   71991",
                    "   71994","   71995","   71998","   74533","   94653")
      then fail(); endif;

!   06/18 cycles

 if ( ( 030000 <= TIME < 090000 ) or ( 150000 <= TIME < 210000 ) )
 and STATID notin ( "   70268","   71847","   71873","   71991",
                    "   71994","   71995","   71998","   74533","   94653")
      then fail(); endif;

     endif;
!====================================================
!  List of PROFILERS used higher than 400hPa
!====================================================
 if ( PRESS <= 400 ) then

  if ( ( TIME >= 210000 or TIME < 030000 ) or ( 90000 <= TIME < 150000 ) )
  and STATID notin ("   70268","   71847","   71991","   71994",
                    "   71995","   74533","   74750")
      then fail(); endif;

!   06/18 cycles

   if( ( 030000 <= TIME < 090000 ) or ( 150000 <= TIME < 210000 ) )
   and STATID notin ("   70268","   71847","   71991","   71994",
                     "   71995","   74533","   74750")
   then fail(); endif;

  endif;

 endif;

 endif;
!###############################################
!  End lists of ALLOWED PROFILERS 
!###############################################
return; endif;


! Do not add any rule here, because this part of the
! blacklist is never processed. Monthly rules must be put into the
! relevant if (OBSTYP = ... ) ... return; endif; construct above.
