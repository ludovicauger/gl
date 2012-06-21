      SUBROUTINE OULAN_INIT
C
C-------------------------------------------------------------------
C
C  - 0 -  Declaration et initialisations des variables
C         --------------------------------------------
C
      IMPLICIT LOGICAL(L)
C

#include "pardimo_oulan.h"
#include "yomddrp_oulan.h"
#include "yomlwp_oulan.h"
#include "yompin_oulan.h"
#include "yomtomv_oulan.h"
#include "yomcsts_oulan.h"
#include "yomctpm_oulan.h"
#include "yomdirs_oulan.h"
C
      REAL*8   ZUN
C
      ZUN = 1.
C
C--------------------------------------------------------------------
C
C  - 1 -  initialisation comdeck YOMDDRP
C         ------------------------------
C
 100  CONTINUE
C
      NLENCD1  = 3072
      NLEND1I  = 1024
      NLEND1C  = 1024
      NLEND1R  = 1024
C
      NCD1LN   =   1
      NCD1IS   =   2
      NCD1TF   =   3
      NCD1TS   =   4
      NCD1IL   =   5
      NCD1LFS  =   6
      NCD1LSS  =   7
      NCD1NL   =   8
      NCD1CT   =   9
      NCD1CD   =  10
      NCD1OT   =  11
      NCD1OD   =  12
      NCD1NS   =  13
      NCD1OP   =  14
      NCD1NPU  =  15
      NCD1NUP  =  16
      NCD1AD   =  17
      NCD1ND   =  18
      NCD1DR   =  19
      NCD1LD   =  20
      NCD1MR   =  21
      NCD1RM   =  22
      NCD1NF   =  23
      NCD1SQ   =  24
      NCD1TM   =  25
      NCD1MOT  =  26
      NCD1TO   =  27
      NCD1NSY  =  28
      NCD1NAI  =  29
      NCD1NSA  =  30
      NCD1NDB  =  31
      NCD1NTE  =  32
      NCD1NPI  =  33
      NCD1NSM  =  34
      NCD1NT   =  35
      NCD1NPA  =  36
      NCD1NSC  =  37
      NCD1NRR  =  38
      NCD1NAL  =  51
      NCD1TVA  =  52
      NCD1CON  =  53
      NCD1NST  =  54
      NCD1NC   =  55
      NCD1BLB  =  56
      NCD11DL  =  57
      NCD11DV  =  58
      NCD11DS  =  59
      NCD1MPF  =  60
      NCD1MSV  =  61
      NCD1MLV  =  62
      NCD1MUV  =  63
C
      NCD1PV1  =   1
      NCD1PV2  =   2
      NCD1PV3  =   3
      NCD1PV4  =   4
      NCD1PV5  =   5
      NCD1PV6  =   6
      NCD1PV7  =   7
      NCD1PV8  =   8
      NCD1EN1  =   1 + NCD1PV8
      NCD1EN2  =   2 + NCD1PV8
      NCD1EN3  =   3 + NCD1PV8
      NCD1EN4  =   4 + NCD1PV8
      NCD1EN5  =   5 + NCD1PV8
      NCD1EN6  =   6 + NCD1PV8
      NCD1EN7  =   7 + NCD1PV8
      NCD1EN8  =   8 + NCD1PV8
      NCD1EN9  =   9 + NCD1PV8
      NCD1EN10 =  10 + NCD1PV8
      NCD1EN11 =  11 + NCD1PV8
      NCD1EN12 =  12 + NCD1PV8
      NCD1EN13 =  13 + NCD1PV8
      NCD1EN14 =  14 + NCD1PV8
      NCD1EN15 =  15 + NCD1PV8
      NCD1EN16 =  16 + NCD1PV8
      NCD1VAT  =   1 + NCD1EN16
C
      NLENCD2  = 3072
      NLEND2I  = 1024
      NLEND2C  = 1024
      NLEND2R  = 1024
C
      NCD2LN   =    1
      NCD2NI   =    2
      NCD2T1   =    3
      NCD2T2   =    4
      NCD2IL   =    5
      NCD2LFS  =    6
      NCD2LSS  =    7
      NCD2LND  =    8
      NCD2TL   =    9
      NCD2TY   =   10
      NCD2TM   =   11
      NCD2SAI1 =   12
      NCD2SAT1 =   13
      NCD2SAI2 =   14
      NCD2SAT2 =   15
      NCD2SAI3 =   16
      NCD2SAT3 =   17
      NCD2SAI4 =   18
      NCD2SAT4 =   19
      NCD2SAI5 =   20
      NCD2SAT5 =   21
      NCD2SAI6 =   22
      NCD2SAT6 =   23
      NCD2NS   =   26
      NCD2SD   =   27
C
      NINTESC  =    1
      NREALSC  =    2
      NCHARSC  =    3
C
C--------------------------------------------------------------------
C
C  - 2 -  initialisation comdeck YOMLWP
C         -----------------------------
C
 200  CONTINUE
C
      NLNFHI   =   28
      NLNFHC   =    8
      NLNFHR   =    6
      NLNOHI   =    0
      NLNOHC   =    0
      NLNOHR   =    0
      NLNFBI   =    8
      NLNFBC   =    0
      NLNFBR   =   12
      NLNRBI   =    1
      NLNRBC   =    0
      NLNRBR   =    2
      NLNOBI   =    0
      NLNOBC   =    0
      NLNOBR   =    0
C
      NCMFHL   = NLNFHI + NLNFHR + NLNFHC
      NCMOHL   = NLNOHI + NLNOHR + NLNOHC
      NCMFBL   = NLNFBI + NLNFBR + NLNFBC
      NCMRBL   = NLNRBI + NLNRBR + NLNRBC
      NCMOBL   = NLNOBI + NLNOBR + NLNOBC
C
      NCMLET   = NCMFHL + NCMOHL
      NCMLBO   = NCMFBL + NCMRBL + NCMOBL
C
      NCMRLN   =    1
      NCMIRLN  =    2
      NCMHLN   =    3
      NCMIHLN  =    4
      NCMHFLN  =    5
      NCMFHILN =    6
      NCMFHCLN =    7
      NCMOHILN =    8
      NCMBLN   =    9
      NCMBILN  =   10
      NCMBFL   =   11
      NCMBFIL  =   12
      NCMBRL   =   13
      NCMBRIL  =   14
      NCMBTL   =   15
      NCMBTIL  =   16
      NCMONM   =   17
      NCMOTP   =   18
      NCMOCH   =   19
      NCMDAT   =   20
      NCMETM   =   21
      NCMNLV   =   22
      NCMRFL   =   23
      NCMRST   =   24
      NCMREV1  =   25
      NCMRBLE  =   26
      NCMBOX   =   27
      NCMSTD   =   28
C
      NCMSID   =   29
      NCMSID2  =   30
      NCMSID3  =   31
      NCMSID4  =   32
      NCMSID5  =   33
      NCMSID6  =   34
      NCMSID7  =   35
      NCMSID8  =   36
C
      NCMLAT   =   37
      NCMLON   =   38
      NCMALT   =   39
      NCMMOR   =   40
      NCMTLA   =   41
      NCMTLO   =   42
C
      NCMINS   =    1
      NCMREV2  =    2
      NCMSOE   =    3
      NCMCHU   =    4
      NCMDPT   =    5
      NCMSLC   =    6
      NCMVS1   =    7
      NCMOZO   =    8
      NCMVS2   =    9
      NCMPP1   =   10
      NCMCLC   =   11
      NCMVS3   =   12
      NCMLSQ   =   13
      NCMHLS   =   14
      NCMSKT   =   15
      NCMPP2   =   16
      NCMVS4   =   17
      NCM1DIT  =   18
      NCM1DER  =   19
      NCM1DCU  =   20
      NCM1DCU1 =   21
      NCM1DPF  =   22
      NCM11DIN =   23
      NCM11DFI =   24
      NCM11DS  =   25
      NCM1DBP  =    1
      NCM1DAP  =    2
      NCM1DBST =    3
      NCM1DAST =    4
      NCM1DB2T =    5
      NCM1DA2T =    6
      NCM1DB2Q =    7
      NCM1DA2Q =    8
      NCM1DBME =    9
      NCM1DAME =   10
      NCM1DBTO =   11
      NCM1DATO =   12
      NCM1DBCP =   13
      NCM1DACP =   14
      NCM1DBCA =   15
      NCM1DACA =   16
      NCM11DL  =   17
      NCM1DVP  =    1
      NCM1DVT1 =    2
      NCM1DVT2 =    3
      NCM1DVQ1 =    4
      NCM1DVQ2 =    5
C
      NO1DVLV   =  40
      NO1DVVA   =   5
      NO1DVSLV  =  16
      NLNOHITOV =   2
      NLNOHTOV  = NCM11DS + NCM11DL + NO1DVLV*NO1DVVA
C
      NCMVNM   =    1
      NCMVCO   =    2
      NCMRDFL  =    3
      NCMFLG   =    4
      NCMDSTA  =    5
      NCMDEV1  =    6
      NCMDBLE  =    7
      NCMESQN  =    8
C
      NCMPPP   =    9
      NCMPRL   =   10
      NCMVAR   =   11
      NCMOMN   =   12
      NCMOMF   =   13
      NCMFOE   =   14
      NCMOER   =   15
      NCMRER   =   16
      NCMPER   =   17
      NCMFGE   =   18
      NCMFGC1  =   19
      NCMFGC2  =   20
C
      NCMRBVC  =    1
      NCMRBPIO =    1
      NCMRBOE  =    2
C
C--------------------------------------------------------------------
C
C  - 3 -  initialisation comdeck YOMTOMV
C         ------------------------------
C
 300  CONTINUE
C
      NSYNOP   =    1
      NAIREP   =    2
      NSATOB   =    3
      NDRIBU   =    4
      NTEMP    =    5
      NPILOT   =    6
      NSATEM   =    7
      NPAOB    =    8
      NSCATT   =    9
      NRAWRA   =   10
C
      NSRSCD   =   11
      NATSCD   =   14
      NSYNOR   =   15
      NSHSCD   =   21
      NABSCD   =   22
      NSHRED   =   23
      NATSHS   =   24
      NAIRCD   =  141
      NCODAR   =   41
      NCOLBA   =  241
      NAMDAR   =  144
      NACARS   =  145
      NSIMAI   =  142
      NSTBCD   =   88
      NSTB86   =   89
      NSST     =  188
      NSTB87   =   90
      NDRBCD   =  165
      NBATHY   =   63
      NTESAC   =   64
      NDERS1   =  160
      NLDTCD   =   35
      NSHTCD   =   36
      NTDROP   =  135
      NROCOB   =   39
      NROCSH   =   40
      NMBTMP   =   37
      NSIMTE   =  137
      NLDPCD   =   32
      NSHPCD   =   33
      NWPPCD   =   34
      NSTMCD   =   86
      NSTOVS   =  186
      NSTDWL   =  185
      NSTTOV   =  184
      NGTSTB   =  200
      NGTST1   =  201
      NGTST2   =  202
      NGTHRB   =  210
      NGTHR1   =  211
      NGTHR2   =  212
      NSSMI    =  215
      NPABCD   =  180
      NSCAT1   =    8
      NSCAT2   =  122
      NSCAT3   =  123
      NRARA1   =    1
C
      NPRESVC  =    1
      NHEIGVC  =    2
      NTOVCVC  =    3
      NSCACVC  =    4
C
      NVNUMB( 1) =   3
      NVNUMB( 2) =   4
      NVNUMB( 3) =   1
      NVNUMB( 4) =  57
      NVNUMB( 5) =  29
      NVNUMB( 6) =   9
      NVNUMB( 7) =  58
      NVNUMB( 8) =   2
      NVNUMB( 9) =  59
      NVNUMB(10) =  39
      NVNUMB(11) =  40
      NVNUMB(12) =  11
      NVNUMB(13) =  30
      NVNUMB(14) =  60
      NVNUMB(15) =  61
      NVNUMB(16) =  62
      NVNUMB(17) =  63
      NVNUMB(18) =  64
      NVNUMB(19) =  65
      NVNUMB(20) =  66
      NVNUMB(21) =  67
      NVNUMB(22) =  68
      NVNUMB(23) =  69
      NVNUMB(24) =  70
      NVNUMB(25) =  71
      NVNUMB(26) =  72
      NVNUMB(27) =  73
      NVNUMB(28) =  74
      NVNUMB(29) =  75
      NVNUMB(30) =  76
      NVNUMB(31) =  77
      NVNUMB(32) =  78
      NVNUMB(33) =  79
      NVNUMB(34) =  80
      NVNUMB(35) =  81
      NVNUMB(36) =  82
      NVNUMB(37) =  83
      NVNUMB(38) =  84
      NVNUMB(39) =  85
      NVNUMB(40) =  86
      NVNUMB(41) =  87
      NVNUMB(42) =  88
      NVNUMB(43) =  89
      NVNUMB(44) =  90
      NVNUMB(45) =  91
      NVNUMB(46) =  92
      NVNUMB(47) = 110
      NVNUMB(48) = 111
      NVNUMB(49) = 112
      NVNUMB(50) = 119
      NVNUMB(51) = 120
      NVNUMB(52) = 121
      NVNUMB(53) = 122
      NVNUMB(54) =   5
      NVNUMB(55) =   6
      NVNUMB(56) =  41
      NVNUMB(57) =  42
      NVNUMB(58) =  19
      NVNUMB(59) = 200
      NVNUMB(60) = 123
      NVNUMB(61) = 124
      NVNUMB(62) = 125
      NVNUMB(63) =   7
      NVNUMB(64) = 126
      NVNUMB(65) = 127
      NVNUMB(66) =   8
      NVNUMB(67) =  56
      NVNUMB(68) = 130
C
C--------------------------------------------------------------------
C
C  - 4 -  initialisation comdeck YOMCSTS
C         ------------------------------
C
 400  CONTINUE
C
C  4.1  unites logiques
C       ---------------
C
      NULOUT   = 6
      NULOBI   = 1
      NULNAM   = 5
C
C  4.2  valeurs manquantes
C       ------------------
C
      NABSI    = 999999
      RABSI    = 1.7000E+38
      NABSO    = NABSI
      RABSO    = RABSI
C
C  4.3  constantes fondamentales
C       ------------------------
C
      RPI   = 2. * ASIN(1.)
      RCLUM = 299792458.
      RHPLA = 6.6260755E-34
      RKBOL = 1.380658E-23
      RNAVO = 6.0221367E+23
C
C  4.4  constantes relatives a la geoide
C       --------------------------------
C
      RG    = 9.80665
      RA    = 6371229.
      R1SA  = SNGL(1.D0/DBLE(RA))
C
C   4.5  constantes radiatives
C        ---------------------
C
      RSIGMA = 2. * RPI**5 * RKBOL**4 / ( 15.* RCLUM**2 * RHPLA**3 )
      RI0    = 1370.
C
C  4.6  constantes thermodynamique, phase gazeuse
C       -----------------------------------------
C
      R      = RNAVO * RKBOL
      RMD    = 28.9644
      RMV    = 18.0153
      RMO3   = 47.9942
      RD     = 1000. * R / RMD
      RV     = 1000. * R / RMV
      RCPD   = 3.5 * RD
      RCVD   = RCPD - RD
      RCPV   = 4. * RV
      RCVV   = RCPV - RV
      RKAPPA = RD / RCPD
      RETV   = RV / RD - 1.
C
C  4.7  constante thermodynamique, phase liquide
C       ----------------------------------------
C
      RCW    = 4218.
C
C  4.8  constante thermodynamique, phase solide
C       ----------------------------------------
C
      RCS    = 2106.
C
C  4.9  constantes thermodynamiques, transition de phases
C       -------------------------------------------------
C
      RTT    = 273.16
      RDT    = 11.82
      RLVTT  = 2.5008E+6
      RLSTT  = 2.8345E+6
      RLVZER = RLVTT + RTT * (RCW-RCPV)
      RLSZER = RLSTT + RTT * (RCS-RCPV)
      RLMLT  = RLSTT - RLVTT
      RATM   = 100000.
C
C  4.10  tension de vapeur saturante
C        ---------------------------
C
      RESTT  = 611.14
      RGAMW  = (RCW-RCPV) / RV
      RBETW  = RLVTT/RV + RGAMW*RTT
      RALPW  = LOG(RESTT) + RBETW/RTT + RGAMW*LOG(RTT)
      RGAMS  = (RCS-RCPV) / RV
      RBETS  = RLSTT/RV + RGAMS*RTT
      RALPS  = LOG(RESTT) + RBETS/RTT + RGAMS*LOG(RTT)
      RGAMD  = RGAMS - RGAMW
      RBETD  = RBETS - RBETW
      RALPD  = RALPS - RALPW
C
C  4.11  autres constantes
C        -----------------
C
      RDERAD   = RPI / 180.
      RADDEG   = 180. / RPI
      RLOG10   = ALOG(10.)
      RCOEF    = RD * RLOG10 / RG
      REPSILON = 1.E-15
C
C--------------------------------------------------------------------
C
C  - 5 -  initialisation comdeck YOMCTPM
C         ------------------------------
C
 500  CONTINUE
C
      DO J=1,JPNXBDM
         CLNMS(J) = '          '
      ENDDO
C
C     CLNMS( 11) = 'SYNOP     '      SYNOP
C     CLNMS( 14) = 'SYNOP     '      SYNOP automatique
C     CLNMS( 15) = 'SYNOR     '      SYNOR
C     CLNMS( 21) = 'SHIP      '      SHIP
C     CLNMS( 24) = 'SHIP      '      SHIP automatique
C     CLNMS( 32) = 'PILOT     '      PILOT
C     CLNMS( 33) = 'PILOTSHIP '      PILOT SHIP
C     CLNMS( 34) = 'EUROPROFIL'      EUROPROFIL
C     CLNMS( 35) = 'TEMP      '      TEMP
C     CLNMS( 36) = 'TEMPSHIP  '      TEMP SHIP
C     CLNMS( 37) = 'TEMPMOBIL '      TEMP mobile
C     CLNMS( 63) = 'BATHY     '      BATHY
C     CLNMS( 64) = 'TESAC     '      TESAC
C     CLNMS( 86) = 'SATEM     '      SATEM 500 km
C     CLNMS( 88) = 'SATOB     '      SATOB
C     CLNMS(135) = 'TEMPDROP  '      TEMP DROP
C     CLNMS(141) = 'AIREP     '      AIREP
C     CLNMS(144) = 'AMDAR     '      AMDAR
C     CLNMS(145) = 'ACAR      '      ACAR
C     CLNMS(165) = 'BUOY      '      BUOY
C     CLNMS(186) = 'TOVS120   '      TOVS
C     CLNMS(213) = 'RADIANCE  '      RADIANCE
C
      CLNMS( 11) = 'SYNOP     '
      CLNMS( 14) = 'SYNOP     '
      CLNMS( 15) = 'SYNOR     '
      CLNMS( 21) = 'SHIP      '
      CLNMS( 24) = 'SHIP      '
      CLNMS( 32) = 'PILOT     '
      CLNMS( 33) = 'PILOTSHIP '
C     CLNMS( 34) = 'EUROPROFIL'
      CLNMS( 35) = 'TEMP      '
      CLNMS( 36) = 'TEMPSHIP  '
      CLNMS( 37) = 'TEMPMOBIL '
      CLNMS( 63) = 'BATHY     '
      CLNMS( 64) = 'TESAC     '
      CLNMS( 86) = 'SATEM     '
      CLNMS( 88) = 'SATOB     '
      CLNMS(135) = 'TEMPDROP  '
      CLNMS(141) = 'AIREP     '
      CLNMS(144) = 'AMDAR     '
      CLNMS(145) = 'ACAR      '
      CLNMS(165) = 'BUOY      '
      CLNMS(186) = 'TOVS120   '
      CLNMS(213) = 'RADIANCE  '
C
C--------------------------------------------------------------------
C
C  - 6 -  initialisation des NAMELIST NADIRS et NANBOB
C         --------------------------------------------
C
 600  CONTINUE
C
C  - 6.1 -  initialisation  NADIRS
C           ----------------------
      NDATE        = 0
      NRESO        = 0
      NDIFFM1      = 0
      NDIFFP1      = 0
      NDIFFM2      = 0
      NDIFFP2      = 0
      NRESUPD      = 0
      NODEPT       = 0
      NINIT        = 0
C
      LSYNOP       = .FALSE.
      LSHIP        = .FALSE.
      LSYNOR       = .FALSE.
      LAIREP       = .FALSE.
      LAMDAR       = .FALSE.
      LSATOB       = .FALSE.
      LSATGEO      = .FALSE.
      LBUOY        = .FALSE.
      LBATHY       = .FALSE.
      LTESAC       = .FALSE.
      LTEMP        = .FALSE.
      LTEMPSHIP    = .FALSE.
      LTEMPMOBIL   = .FALSE.
      LPILOT       = .FALSE.
      LPILOTSHIP   = .FALSE.
      LPILOTMOBIL  = .FALSE.
      LSATEM       = .FALSE.
      LTOVS120     = .FALSE.
      LHIRS        = .FALSE.
      LMSU         = .FALSE.
      LSSU         = .FALSE.
      LTVQEP       = .FALSE.
      LERS1UWI     = .FALSE.
      LEUROPROFIL  = .FALSE.
      LZONEA       = .TRUE.
      LZONEB       = .FALSE.
      LZONEC       = .FALSE.
      LNIVPA       = .FALSE.
      LNIVPB       = .FALSE.
      LNIVPC       = .FALSE.
      LINCRE       = .FALSE.
      LRH2Q        = .FALSE.
      LFTSYSUP     = .FALSE.
C
      ALANZA       = 90.
      ALASZA       = -90.
      ALOOZA       = -180.
      ALOEZA       = 180.
C
      ALANZB       = 0.
      ALASZB       = 0.
      ALOOZB       = 0.
      ALOEZB       = 0.
C
      ALANZC       = 0.
      ALASZC       = 0.
      ALOOZC       = 0.
      ALOEZC       = 0.
C
      NIVPHA       = 1
      NIVPBA       = 200000
C
      NIVPHB       = 0
      NIVPBB       = 0
C
      NIVPHC       = 0
      NIVPBC       = 0
C
      DO JST=1,JPXSTSAT
         MSTSATID(JST) = 0
      ENDDO
C
      DO JST=1,JPXSTPRD
         MSTPRDID(JST) = 0
      ENDDO
C
      NBSTSAT      = 3
C
C  1 --> NOAA-11
C  2 --> NOAA-14
C  3 --> NOAA-15
C
      NBSTPRD      = 2
C
C  1 --> Lannion
C  2 --> Nesdis
C
      MSTSATID(1)  = 203
      MSTSATID(2)  = 205
      MSTSATID(3)  = 206
      MSTPRDID(1)  = 211
      MSTPRDID(2)  =   7
C
C  - 6.2 -  initialisation  NANBOB
C           ----------------------
C
      NBSYNOP      = 0
      NBSHIP       = 0
      NBSYNOR      = 0
      NBAIREP      = 0
      NBAMDAR      = 0
      NBACAR       = 0
      NBSATOB      = 0
      NBSATGEO     = 0
      NBBUOY       = 0
      NBBATHY      = 0
      NBTESAC      = 0
      NBTEMP       = 0
      NBTEMPSHIP   = 0
      NBTEMPDROP   = 0
      NBTEMPMOBIL  = 0
      NBPILOT      = 0
      NBPILOTSHIP  = 0
      NBPILOTMOBIL = 0
      NBSATEM      = 0
      NBTOVS120    = 0
      NBERS1UWI    = 0
      NBEUROPROFIL = 0
C
C--------------------------------------------------------------------
C
C  - 7 -  initialisation comdeck YOMPIN
C         -----------------------------
C
 700  CONTINUE
C
      NCILET   =   12
      NCILBO   =    5
C
      NCIRLN   =    1
      NCIOTP   =    2
      NCIOCH   =    3
      NCILAT   =    4
      NCILON   =    5
      NCIDAT   =    6
      NCIETM   =    7
      NCISID   =    8
      NCIALT   =    9
      NCINLV   =   10
      NCIRFL   =   11
      NCISTD   =   12
C
      NCIVNM   =    1
      NCIPPP   =    2
      NCIPRL   =    3
      NCIVAR   =    4
      NCIFLG   =    5
C
C--------------------------------------------------------------------
C
C  - 8 -  fin du sous-programme
C          ---------------------
C
 800  CONTINUE
C
      RETURN
      END
