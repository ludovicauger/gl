      SUBROUTINE OULAN_INIT
C
C-------------------------------------------------------------------
C Modifications
C   24/08/1999 : Puech D. : elimination yomlwp, yomddrp, yomctpm
C-------------------------------------------------------------------
C
C  - 0 -  Declaration et initialisations des variables
C         --------------------------------------------
C
      IMPLICIT LOGICAL(L)
C

#include "oulan_pardimo.h"
#include "oulan_yomtomv.h"
#include "oulan_yompin.h"
#include "oulan_yomcsts.h"
#include "oulan_yomdirs.h"
C
      REAL*8   ZUN
C
      ZUN = 1.
C
C--------------------------------------------------------------------
C
C  - 1 -  initialisation comdeck YOMTOMV
C         ------------------------------
C
 100  CONTINUE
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
      NEWPCD   =  134
      NMBPLT   =  132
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
C  - 2 -  initialisation comdeck YOMCSTS
C         ------------------------------
C
 200  CONTINUE
C
C  2.1  unites logiques
C       ---------------
C
      NULOUT   = 6
      NULOBI   = 1
      NULNAM   = 5
C
C  2.2  valeurs manquantes
C       ------------------
C
      NABSI    = 999999
      RABSI    = 1.7000E+38
      NABSO    = NABSI
      RABSO    = RABSI
C
C  2.3  constantes fondamentales
C       ------------------------
C
      RPI   = 2. * ASIN(1.)
      RCLUM = 299792458.
      RHPLA = 6.6260755E-34
      RKBOL = 1.380658E-23
      RNAVO = 6.0221367E+23
C
C  2.4  constantes relatives a la geoide
C       --------------------------------
C
      RG    = 9.80665
      RA    = 6371229.
      R1SA  = SNGL(1.D0/DBLE(RA))
C
C  2.5  constantes radiatives
C        ---------------------
C
      RSIGMA = 2. * RPI**5 * RKBOL**4 / ( 15.* RCLUM**2 * RHPLA**3 )
      RI0    = 1370.
C
C  2.6  constantes thermodynamique, phase gazeuse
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
C  2.7  constante thermodynamique, phase liquide
C       ----------------------------------------
C
      RCW    = 4218.
C
C  2.8  constante thermodynamique, phase solide
C       ----------------------------------------
C
      RCS    = 2106.
C
C  2.9  constantes thermodynamiques, transition de phases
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
C  2.10  tension de vapeur saturante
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
C  2.11  autres constantes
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
C  - 3 -  initialisation des NAMELIST NADIRS et NANBOB
C         --------------------------------------------
C
 300  CONTINUE
C
C  - 3.1 -  initialisation  NADIRS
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
      LEUROPROFIL  = .FALSE.
      LPROFILER    = .FALSE.
      LSATEM       = .FALSE.
      LMOD1C       = .FALSE.
      LTOVS120     = .FALSE.
      LHIRS        = .FALSE.
      LMSU         = .FALSE.
      LSSU         = .FALSE.
      LTVQEP       = .FALSE.
      LATOVS       = .FALSE.
      LHIRSA       = .FALSE.
      LAMSUA       = .FALSE.
      LAMSUB       = .FALSE.
      LERS1UWI     = .FALSE.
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
      NBATOVS      = 0
      NBERS1UWI    = 0
      NBEUROPROFIL = 0
      NBPROFILER   = 0
C
C--------------------------------------------------------------------
C
C  - 4 -  initialisation comdeck YOMPIN
C         -----------------------------
C
 400  CONTINUE
C
      NCILET   =   12
      NCILBO   =    5

C--------------------------------------------------------------------
C
C  - 5 -  fin du sous-programme
C          ---------------------
C
 500  CONTINUE
C
      RETURN
      END
