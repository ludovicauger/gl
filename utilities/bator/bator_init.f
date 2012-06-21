      SUBROUTINE BATOR_INIT
C
C-------------------------------------------------------------------
C
C  - 0 -  Declaration et initialisations des variables
C         --------------------------------------------
C
      IMPLICIT LOGICAL(L)
C

#include "pardimo_bator.h"
#include "yomddrp_bator.h"
#include "yomlwp_bator.h"
#include "yompin_bator.h"
#include "yomtomv_bator.h"
#include "yomatms_bator.h"
#include "yomctpm_bator.h"
#include "nadirs_bator.h"
#include "nanbob_bator.h"
#include "yomdirs_bator.h"
#include "yomnbob_bator.h"
#include "yomcsts_bator.h"
#include "yomsigo_bator.h"

C
      REAL*8   ZUN
      REAL     ZCOEF(5)
C

#include "yomfonc_bator.h"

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
      NCD1NSSM =  39
      NCD1AL   =  51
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
      NCD1NBS  =  64
      NCD11BSD =  65
      NCD11BST =  66
      NCD12BSD =  67
      NCD12BST =  68
      NCD13BSD =  69
      NCD13BST =  70
      NCD14BSD =  71
      NCD14BST =  72
      NCD15BSD =  73
      NCD15BST =  74
      NCD11DLS =  75
      NCD11DVS =  76
      NCD11DSS =  77
C
      NCD1TSL_NUMSLOTS      = 101
      NCD1TSL_WORDS         = 102
      NCD1TSL_INIT_DATE     = 103
      NCD1TSL_INIT_TIME     = 104
      NCD1TSL_BACKWARD_TIME = 105
      NCD1TSL_FORWARD_TIME  = 106
      NCD1TSL_TIME_DELTA    = 107
      NCD1TSL_TIMESLOT_NO   = 108
      NCD1TSL_END_DATE      = 109
      NCD1TSL_END_TIME      = 110
      NCD1TSL_DATALEN       = 111
      NCD1TSL_NOBS          = 112
      NCD1TSL_WEIGHT        = 113
      NCD1TSL_NWLAT         = 114
      NCD1TSL_NWLON         = 115
      NCD1TSL_SELAT         = 116
      NCD1TSL_SELON         = 117
      NCD1TSL_OBSTYPE1      = 118
      NCD1TSL_OBSTYPE2      = 119
      NCD1TSL_OBSTYPE3      = 120
      NCD1TSL_OBSTYPE4      = 121
      NCD1TSL_OBSTYPE5      = 122
      NCD1TSL_OBSTYPE6      = 123
      NCD1TSL_OBSTYPE7      = 124
      NCD1TSL_OBSTYPE8      = 125
      NCD1TSL_OBSTYPE9      = 126
      NCD1TSL_OBSTYPE10     = 127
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
C  - 2 -  initialisation comdeck YOMTOMV
C         ------------------------------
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
C  initialisation des codes de messages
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
      NSTB87   =   90
      NSST     =  188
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
C  - 3 -  initialisation comdeck YOMLWP
C         -----------------------------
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
      NCMFBL   = NLNFBI + NLNFBR + NLNFBC
      NCMRBL   = NLNRBI + NLNRBR + NLNRBC
C
      NLNOBI(NSYNOP) = 2
      NLNOBI(NAIREP) = 1
      NLNOBI(NSATOB) = 1
      NLNOBI(NDRIBU) = 1
      NLNOBI(NTEMP ) = 2
      NLNOBI(NPILOT) = 2
      NLNOBI(NSATEM) = 1
      NLNOBI(NSCATT) = 1
C
      NLNOBR(NTEMP ) = 3
      NLNOBR(NPILOT) = 3
      NLNOBR(NSCATT) = 6
C
      DO JTO=1,JPNOTP
        NCMOHL(JTO) = NLNOHI(JTO) + NLNOHR(JTO) + NLNOHC(JTO)
        NCMOBL(JTO) = NLNOBI(JTO) + NLNOBR(JTO) + NLNOBC(JTO)
        NCMLET(JTO) = NCMFHL + NCMOHL(JTO)
        NCMLBO(JTO) = NCMFBL + NCMRBL + NCMOBL(JTO)
      ENDDO
C
      NCMLET_OLD = 42
      NCMLBO_OLD = 27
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
      NO1DVLV  =  40
      NO1DVVA  =   5
      NO1DVSLV =  16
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
      NCM1DVP  =    1
      NCM1DVT1 =    2
      NCM1DVT2 =    3
      NCM1DVQ1 =    4
      NCM1DVQ2 =    5
C
      NLNOHITOV = 2
      NCM11DL   = NCM11DS + NO1DVSLV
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
      NULOBI   = 11
      NULOBO   = 12
      NULFLN   = 13
      NULNAM   = 14
      NULCOB   = 15
      NULCOBA  = 16
C
C  4.2  valeurs manquantes
C       ------------------
C
      NABSI    = 999999
      RABSI    = 1.7000E+38
      NABSO    = 2147483647
      RABSO    = - NABSO
C
C  4.3  constantes fondamentales
C       ------------------------
C
      RPI      = 2. * ASIN(1.)
      RCLUM    = 299792458.
      RHPLA    = 6.6260755E-34
      RKBOL    = 1.380658E-23
      RNAVO    = 6.0221367E+23
C
C  4.4  constantes astronomiques
C       ------------------------
C
      RDAY     = 86400.
      REA      = 149597870000.
      REPSM    = 0.409093
C
      RSIYEA   = 365.25 * RDAY * 2. * RPI / 6.283076
      RSIDAY   = RDAY / ( 1. + RDAY/RSIYEA )
      ROMEGA   = 2. * RPI / RSIDAY
c
C  4.5  constantes relatives a la geoide
C       --------------------------------
C
      RG       = 9.80665
      RA       = 6371229.
      R1SA     = SNGL(1.D0/DBLE(RA))
C
C  4.6  constantes radiatives
C       ---------------------
C
      RSIGMA   = 2. * RPI**5 * RKBOL**4 / ( 15.* RCLUM**2 * RHPLA**3 )
      RI0      = 1370.
C
C  4.7  constantes thermodynamique, phase gazeuse
C       -----------------------------------------
C
      R        = RNAVO * RKBOL
      RMD      = 28.9644
      RMV      = 18.0153
      RMO3     = 47.9942
      RD       = 1000. * R / RMD
      RV       = 1000. * R / RMV
      RCPD     = 3.5 * RD
      RCVD     = RCPD - RD
      RCPV     = 4. * RV
      RCVV     = RCPV - RV
      RKAPPA   = RD / RCPD
      RETV     = RV / RD - 1.
C
C  4.8  constante thermodynamique, phase liquide
C       ----------------------------------------
C
      RCW      = 4218.
C
C  4.9  constante thermodynamique, phase solide
C       ----------------------------------------
C
      RCS      = 2106.
C
C  4.10  constantes thermodynamiques, transition de phases
C        -------------------------------------------------
C
      RTT      = 273.16
      RDT      = 11.82
      RLVTT    = 2.5008E+6
      RLSTT    = 2.8345E+6
      RLVZER   = RLVTT + RTT * (RCW-RCPV)
      RLSZER   = RLSTT + RTT * (RCS-RCPV)
      RLMLT    = RLSTT - RLVTT
      RATM     = 100000.
C
C  4.11  tension de vapeur saturante
C        ---------------------------
C
      RESTT    = 611.14
      RGAMW    = (RCW-RCPV) / RV
      RBETW    = RLVTT/RV + RGAMW*RTT
      RALPW    = LOG(RESTT) + RBETW/RTT + RGAMW*LOG(RTT)
      RGAMS    = (RCS-RCPV) / RV
      RBETS    = RLSTT/RV + RGAMS*RTT
      RALPS    = LOG(RESTT) + RBETS/RTT + RGAMS*LOG(RTT)
      RGAMD    = RGAMS - RGAMW
      RBETD    = RBETS - RBETW
      RALPD    = RALPS - RALPW
C
C  4.12  autres constantes
C        -----------------
C
      RDERAD   = RPI / 180.
      RADDEG   = 180. / RPI
      RLOG10   = ALOG(10.)
      RCOEF    = RD * RLOG10 / RG
      REPSILON = 1.E-15
C
C     CCOEFB(1)  = 'COEF_BIA_202'
C     CCOEFB(2)  = 'COEF_BIA_204'
C     CCOEFB(3)  = 'COEF_BIA_205'
C     CCOEFBA(1) = 'COEF_ANG_202'
C     CCOEFBA(2) = 'COEF_ANG_204'
C     CCOEFBA(3) = 'COEF_ANG_205'
C
C--------------------------------------------------------------------
C
C  - 5 -  initialisation comdeck YOMATMS
C         ------------------------------
C
 500  CONTINUE
C
C  RATMSZ : altitude du changement de gradient vertical de temperature
C  RATMSP : pression a cette altitude
C  RATMST : temperature a cette meme altitude
C  RDTDZ  : gradient vertical de temperature au-dessus de cette altitude
C
      RATMSZ(1)    =       0.
      RATMSZ(2)    =  11 000.
      RATMSZ(3)    =  20 000.
      RATMSZ(4)    =  32 100.
      RATMSZ(5)    =  47 400.
      RATMSZ(6)    =  51 400.
      RATMSZ(7)    =  71 700.
      RATMSZ(8)    =  85 700.
      RATMSZ(9)    = 100 000.
C
      RDTDZ(1) = -6.5E-3
      RDTDZ(2) = 0.
      RDTDZ(3) = 1.E-3
      RDTDZ(4) = 2.75E-3
      RDTDZ(5) = 0.
      RDTDZ(6) = -2.75E-3
      RDTDZ(7) = -1.97E-3
      RDTDZ(8) = 0.
      RDTDZ(9) = 0.
C
      RATMST(1)    = 288.15
      RATMSP(1)    = 101325.
C
         DO 501 J=1,JPNVAS-1
         ZZDT = RDTDZ(J)
         ZZDZ = RATMSZ(J+1) - RATMSZ(J)
C
            IF ( ZZDT.NE.0. ) THEN
               RATMST(J+1) = RATMST(J) + ZZDT*ZZDZ
               RATMSP(J+1) = RATMSP(J) *
     S                      (1.+ZZDT*ZZDZ/RATMST(J))**(-RG/RD/ZZDT)
            ELSE
               RATMST(J+1) = RATMST(J)
               RATMSP(J+1) = RATMSP(J) * EXP( -RG/RD/RATMST(J)*ZZDZ )
            ENDIF
C
 501     CONTINUE
C
C--------------------------------------------------------------------
C
C  - 6 -  initialisation comdeck YOMCTPM
C         ------------------------------
C
 600  CONTINUE
C
         DO 601 J=1,JPNXBDM
         CLNMS(J) = '          '
 601     CONTINUE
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
      CLNMS( 34) = 'EUROPROFIL'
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
C  - 7 -  initialisation de la NAMELIST NADIRS
C         ------------------------------------
C
 700  CONTINUE
C
      LMODAI  = .FALSE.
      LINCRE  = .FALSE.
      NRESUPD = 0
      NODEPT  = 0
C
C--------------------------------------------------------------------
C
C  - 8 -  initialisation comdeck YOMPIN
C         -----------------------------
C
 800  CONTINUE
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
C  - 9 -  lecture des NAMELIST
C         --------------------
C
 900  CONTINUE
C
      OPEN (NULNAM,FILE='NAMELIST',STATUS='OLD',FORM='FORMATTED')
      READ (NULNAM,NADIRS,ERR=901,END=903)
      CLOSE (NULNAM)
      GOTO 905
C
 901  WRITE (NULOUT,902)
 902  FORMAT(/,' erreur lecture NADIRS ',/)
      STOP
C
 903  WRITE (NULOUT,904)
 904  FORMAT(/,' fin de fichier sans NADIRS ',/)
      STOP
C
 905  IF ( LINCRE ) THEN
         NCMLBO   = NCMLBO + NRESUPD*(4+NODEPT)
         NCMRBL   = NCMRBL + NRESUPD*(4+NODEPT)
         NCMRBPIO = NRESUPD*(4+NODEPT) + 1
         NCMRBOE  = NRESUPD*(4+NODEPT) + 2
      ENDIF
C
C--------------------------------------------------------------------
C
C  - 10 -  initialisation comdeck YOMSIGO
C          ------------------------------
C
1000  CONTINUE
C
C  - 10.1 -  valeurs de reference
C            --------------------
C
      REF_STAT( 1,1) = 100000.
      REF_STAT( 2,1) =  95000.
      REF_STAT( 3,1) =  90000.
      REF_STAT( 4,1) =  85000.
      REF_STAT( 5,1) =  80000.
      REF_STAT( 6,1) =  70000.
      REF_STAT( 7,1) =  60000.
      REF_STAT( 8,1) =  50000.
      REF_STAT( 9,1) =  40000.
      REF_STAT(10,1) =  30000.
      REF_STAT(11,1) =  25000.
      REF_STAT(12,1) =  20000.
      REF_STAT(13,1) =  15000.
      REF_STAT(14,1) =  10000.
      REF_STAT(15,1) =   7000.
      REF_STAT(16,1) =   5000.
      REF_STAT(17,1) =   3000.
      REF_STAT(18,1) =   2000.
      REF_STAT(19,1) =   1000.
C
      REF_STAT( 1,2) =  8.00
      REF_STAT( 2,2) =  8.20
      REF_STAT( 3,2) =  8.60
      REF_STAT( 4,2) =  9.00
      REF_STAT( 5,2) =  9.40
      REF_STAT( 6,2) =  9.90
      REF_STAT( 7,2) = 11.50
      REF_STAT( 8,2) = 12.80
      REF_STAT( 9,2) = 14.40
      REF_STAT(10,2) = 16.40
      REF_STAT(11,2) = 17.70
      REF_STAT(12,2) = 19.20
      REF_STAT(13,2) = 22.60
      REF_STAT(14,2) = 25.00
      REF_STAT(15,2) = 27.40
      REF_STAT(16,2) = 30.00
      REF_STAT(17,2) = 33.00
      REF_STAT(18,2) = 35.50
      REF_STAT(19,2) = 40.00
C
      REF_STAT( 1,3) =  1.90
      REF_STAT( 2,3) =  1.80
      REF_STAT( 3,3) =  1.70
      REF_STAT( 4,3) =  1.60
      REF_STAT( 5,3) =  1.50
      REF_STAT( 6,3) =  1.40
      REF_STAT( 7,3) =  1.40
      REF_STAT( 8,3) =  1.40
      REF_STAT( 9,3) =  1.40
      REF_STAT(10,3) =  1.50
      REF_STAT(11,3) =  1.60
      REF_STAT(12,3) =  1.70
      REF_STAT(13,3) =  1.80
      REF_STAT(14,3) =  1.90
      REF_STAT(15,3) =  2.00
      REF_STAT(16,3) =  2.10
      REF_STAT(17,3) =  2.20
      REF_STAT(18,3) =  2.30
      REF_STAT(19,3) =  2.40
C
      REF_STAT( 1,4) =  2.50
      REF_STAT( 2,4) =  2.50
      REF_STAT( 3,4) =  2.50
      REF_STAT( 4,4) =  2.60
      REF_STAT( 5,4) =  2.70
      REF_STAT( 6,4) =  2.80
      REF_STAT( 7,4) =  3.20
      REF_STAT( 8,4) =  3.50
      REF_STAT( 9,4) =  3.90
      REF_STAT(10,4) =  4.20
      REF_STAT(11,4) =  4.40
      REF_STAT(12,4) =  4.60
      REF_STAT(13,4) =  4.60
      REF_STAT(14,4) =  4.60
      REF_STAT(15,4) =  4.60
      REF_STAT(16,4) =  4.70
      REF_STAT(17,4) =  5.00
      REF_STAT(18,4) =  5.20
      REF_STAT(19,4) =  5.40
C
      REF_SST = 300000.
C
C  - 10.2 -  normalisation
C            -------------
C
      DO JI = 1 , JPNVS
        REF_STAT(JI,2) = RG * REF_STAT(JI,2)
        REF_STAT(JI,5) = 0.5 * (RD*REF_STAT(JI,3) / REF_STAT(JI,2))**2
        REF_STAT(JI,5) = REAL(NINT(REF_STAT(JI,5)*100.)) * 0.01
        REF_STAT(JI,6) = REF_STAT(JI,2) / (REF_STAT(JI,4)*ROMEGA)
        REF_STAT(JI,6) = REAL(NINT(REF_STAT(JI,6)*0.0001)) * 10000.
      ENDDO
C
C  - 10.3 -  initialisation par defaut
C            -------------------------
C
      ECTERO = 9999.99
      ETEOST = 9999.99
C
C  - 10.4 -  alimentation ECTERO        1 = geopotentiel
C            -------------------        2 = temperature
C                                       3 = composante du vent
C                                       4 = humidite relative
C                                       5 = SST
C  SYNOP
C  -----
C
      ECTERO(NSYNOP,1,1,1) = 8.0 * RG
      ECTERO(NSYNOP,1,2,1) = 1.4
      ECTERO(NSYNOP,1,3,1) = 2.0
      ECTERO(NSYNOP,1,4,1) = 0.1
      ECTERO(NSYNOP,1,5,1) = 1.5
C
C  SHIP
C  ----
C
      ECTERO(NSYNOP,2,1,1) = 8.0 * RG
      ECTERO(NSYNOP,2,2,1) = 1.4
      ECTERO(NSYNOP,2,3,1) = 3.0
      ECTERO(NSYNOP,2,4,1) = 0.1
      ECTERO(NSYNOP,2,5,1) = 1.5
C
C  BUOY
C  ----
C
      ECTERO(NDRIBU,1,1,1) = 8.0 * RG
      ECTERO(NDRIBU,1,2,1) = 1.4
      ECTERO(NDRIBU,1,3,1) = 3.0
      ECTERO(NDRIBU,1,5,1) = 1.5
C
C  SATOB    1 METEOSAT
C  -----    2 GOES
C           3 satellite japonais
C           4 satellite indien
C           5 autre
C
      ZCOEF(1) = 1.1
      ZCOEF(2) = 1.1
      ZCOEF(3) = 1.3
      ZCOEF(4) = 1.4
      ZCOEF(5) = 1.5
C
      DO J=1,JPNVS
        DO JJ=1,5
          ECTERO(NSATOB,JJ,3,J) = REF_STAT(J,4) * ZCOEF(JJ)
        ENDDO
      ENDDO
C
C  AIREP
C  ----
C
C           vent
C
      ECTERO(NAIREP,1,3, 1) = 2.5
      ECTERO(NAIREP,1,3, 2) = 2.5
      ECTERO(NAIREP,1,3, 3) = 2.5
      ECTERO(NAIREP,1,3, 4) = 2.6
      ECTERO(NAIREP,1,3, 5) = 2.7
      ECTERO(NAIREP,1,3, 6) = 2.8
      ECTERO(NAIREP,1,3, 7) = 3.2
      ECTERO(NAIREP,1,3, 8) = 3.4
      ECTERO(NAIREP,1,3, 9) = 3.8
      ECTERO(NAIREP,1,3,10) = 4.0
      ECTERO(NAIREP,1,3,11) = 4.1
      ECTERO(NAIREP,1,3,12) = 4.2
      ECTERO(NAIREP,1,3,13) = 4.2
      ECTERO(NAIREP,1,3,14) = 4.2
      ECTERO(NAIREP,1,3,15) = 4.2
      ECTERO(NAIREP,1,3,16) = 4.3
      ECTERO(NAIREP,1,3,17) = 4.6
      ECTERO(NAIREP,1,3,18) = 4.8
      ECTERO(NAIREP,1,3,19) = 5.0
C
C           temperature
C
      ECTERO(NAIREP,1,2, 1) = 1.9
      ECTERO(NAIREP,1,2, 2) = 1.8
      ECTERO(NAIREP,1,2, 3) = 1.7
      ECTERO(NAIREP,1,2, 4) = 1.6
      ECTERO(NAIREP,1,2, 5) = 1.5
      ECTERO(NAIREP,1,2, 6) = 1.4
      ECTERO(NAIREP,1,2, 7) = 1.4
      ECTERO(NAIREP,1,2, 8) = 1.4
      ECTERO(NAIREP,1,2, 9) = 1.4
      ECTERO(NAIREP,1,2,10) = 1.5
      ECTERO(NAIREP,1,2,11) = 1.6
      ECTERO(NAIREP,1,2,12) = 1.7
      ECTERO(NAIREP,1,2,13) = 1.8
      ECTERO(NAIREP,1,2,14) = 1.9
      ECTERO(NAIREP,1,2,15) = 2.0
      ECTERO(NAIREP,1,2,16) = 2.1
      ECTERO(NAIREP,1,2,17) = 2.2
      ECTERO(NAIREP,1,2,18) = 2.3
      ECTERO(NAIREP,1,2,19) = 2.4
C
C  TEMP
C  ----
C
C           vent
C
      ECTERO(NTEMP ,1,3, 1) = 2.3
      ECTERO(NTEMP ,1,3, 2) = 2.3
      ECTERO(NTEMP ,1,3, 3) = 2.3
      ECTERO(NTEMP ,1,3, 4) = 2.4
      ECTERO(NTEMP ,1,3, 5) = 2.5
      ECTERO(NTEMP ,1,3, 6) = 2.5
      ECTERO(NTEMP ,1,3, 7) = 2.8
      ECTERO(NTEMP ,1,3, 8) = 3.0
      ECTERO(NTEMP ,1,3, 9) = 3.3
      ECTERO(NTEMP ,1,3,10) = 3.6
      ECTERO(NTEMP ,1,3,11) = 3.7
      ECTERO(NTEMP ,1,3,12) = 3.8
      ECTERO(NTEMP ,1,3,13) = 3.8
      ECTERO(NTEMP ,1,3,14) = 3.8
      ECTERO(NTEMP ,1,3,15) = 3.8
      ECTERO(NTEMP ,1,3,16) = 3.9
      ECTERO(NTEMP ,1,3,17) = 4.1
      ECTERO(NTEMP ,1,3,18) = 4.3
      ECTERO(NTEMP ,1,3,19) = 4.5
C
C           temperature
C
      ECTERO(NTEMP ,1,2, 1) = 1.7
      ECTERO(NTEMP ,1,2, 2) = 1.6
      ECTERO(NTEMP ,1,2, 3) = 1.5
      ECTERO(NTEMP ,1,2, 4) = 1.4
      ECTERO(NTEMP ,1,2, 5) = 1.4
      ECTERO(NTEMP ,1,2, 6) = 1.3
      ECTERO(NTEMP ,1,2, 7) = 1.3
      ECTERO(NTEMP ,1,2, 8) = 1.3
      ECTERO(NTEMP ,1,2, 9) = 1.3
      ECTERO(NTEMP ,1,2,10) = 1.4
      ECTERO(NTEMP ,1,2,11) = 1.5
      ECTERO(NTEMP ,1,2,12) = 1.5
      ECTERO(NTEMP ,1,2,13) = 1.6
      ECTERO(NTEMP ,1,2,14) = 1.6
      ECTERO(NTEMP ,1,2,15) = 1.6
      ECTERO(NTEMP ,1,2,16) = 1.7
      ECTERO(NTEMP ,1,2,17) = 1.8
      ECTERO(NTEMP ,1,2,18) = 1.9
      ECTERO(NTEMP ,1,2,19) = 2.0
C
C           geopotentiel
C
      ECTERO(NTEMP ,1,1, 1) =  8.0 * RG
      ECTERO(NTEMP ,1,1, 2) =  8.2 * RG
      ECTERO(NTEMP ,1,1, 3) =  8.6 * RG
      ECTERO(NTEMP ,1,1, 4) =  9.0 * RG
      ECTERO(NTEMP ,1,1, 5) =  9.4 * RG
      ECTERO(NTEMP ,1,1, 6) =  9.9 * RG
      ECTERO(NTEMP ,1,1, 7) = 11.4 * RG
      ECTERO(NTEMP ,1,1, 8) = 12.7 * RG
      ECTERO(NTEMP ,1,1, 9) = 14.0 * RG
      ECTERO(NTEMP ,1,1,10) = 16.0 * RG
      ECTERO(NTEMP ,1,1,11) = 15.7 * RG
      ECTERO(NTEMP ,1,1,12) = 17.2 * RG
      ECTERO(NTEMP ,1,1,13) = 20.1 * RG
      ECTERO(NTEMP ,1,1,14) = 22.0 * RG
      ECTERO(NTEMP ,1,1,15) = 24.4 * RG
      ECTERO(NTEMP ,1,1,16) = 27.0 * RG
      ECTERO(NTEMP ,1,1,17) = 30.0 * RG
      ECTERO(NTEMP ,1,1,18) = 31.5 * RG
      ECTERO(NTEMP ,1,1,19) = 36.0 * RG
C
C           humidite relative
C
      DO J1 = 1 , JPNVS
        ECTERO(NTEMP,1,4,J1) = 0.12
      ENDDO
C
C  PILOT
C  -----
C
      DO J1 = 1 , JPNVS
        ECTERO(NPILOT,1,3,J1) = ECTERO(NTEMP,1,3,J1)
      ENDDO
C
C  - 10.5 -  alimentation ETEOST et ETEOHU
C            -----------------------------
C
      ZEPST = 1.5
      IJ    = 0
C
      DO JB = 1 , JPNVS-1
        DO JH = JB+1 , JPNVS
          IJ = IJ + 1
          ETEOST(IJ) = ZEPST * FSIGDZ(REF_STAT(JB,2),REF_STAT(JH,2),
     &       LOG(REF_STAT(JB,1)),LOG(REF_STAT(JH,1)),REF_STAT(JH,5))
        ENDDO
      ENDDO
C
      ETEOHU(1) = 0.20
      ETEOHU(2) = 0.17
      ETEOHU(3) = 0.14
C
      ETEOST(1) = 69. * RG
      ETEOST(2) = 32. * RG
      ETEOST(3) = 40. * RG
      ETEOST(4) = 49. * RG
      ETEOST(5) = 23. * RG
      ETEOST(6) = 16. * RG
      ETEOST(7) = 18. * RG
C
C  - 10.6 -  impression
C            ----------
C
      ILIMPRIME = 0
      IF ( ILIMPRIME.EQ.0 ) GOTO 1100
C
      WRITE (NULOUT,1001)
C
      DO J=1,JPNVS
        WRITE (NULOUT,1002) (REF_STAT(J,JJ),JJ=1,6)
      ENDDO
C
      WRITE (NULOUT,1010)
      WRITE (NULOUT,1011)
      WRITE (NULOUT,1012) ECTERO(NSYNOP,1,1,1)/RG,
     &                    (ECTERO(NSYNOP,1,JJ,1),JJ=2,4)
      WRITE (NULOUT,1013) ECTERO(NSYNOP,2,1,1)/RG,
     &                    (ECTERO(NSYNOP,2,JJ,1),JJ=2,5)
C
      WRITE (NULOUT,1020)
      WRITE (NULOUT,1021) (ECTERO(NAIREP,1,3,J1),J1=1,JPNVS)
      WRITE (NULOUT,1022) (ECTERO(NAIREP,1,2,J1),J1=1,JPNVS)
C
      WRITE (NULOUT,1030)
      WRITE (NULOUT,1031) (ECTERO(NSATOB,1,3,J1),J1=1,JPNVS)
      WRITE (NULOUT,1032) (ECTERO(NSATOB,2,3,J1),J1=1,JPNVS)
      WRITE (NULOUT,1033) (ECTERO(NSATOB,3,3,J1),J1=1,JPNVS)
      WRITE (NULOUT,1034) (ECTERO(NSATOB,4,3,J1),J1=1,JPNVS)
      WRITE (NULOUT,1035) (ECTERO(NSATOB,5,3,J1),J1=1,JPNVS)
C
      WRITE (NULOUT,1040)
      WRITE (NULOUT,1041) ECTERO(NDRIBU,1,1,1)/RG,
     &                    ECTERO(NDRIBU,1,2,1),ECTERO(NDRIBU,1,3,1),
     &                    ECTERO(NDRIBU,1,5,1)
C
      WRITE (NULOUT,1050)
      WRITE (NULOUT,1051) (ECTERO(NTEMP,1,1,J1)/RG,J1=1,JPNVS)
      WRITE (NULOUT,1052) (ECTERO(NTEMP,1,2,J1),J1=1,JPNVS)
      WRITE (NULOUT,1053) (ECTERO(NTEMP,1,3,J1),J1=1,JPNVS)
      WRITE (NULOUT,1054) (ECTERO(NTEMP,1,4,J1),J1=1,10)
C
      WRITE (NULOUT,1060)
      WRITE (NULOUT,1061) (ECTERO(NPILOT,1,3,J1),J1=1,JPNVS)
C
      WRITE(NULOUT,1070)
      WRITE(NULOUT,1071) (NINT(REF_STAT(J,1)*.01),J=JPNVS,2,-1)
C
      J0 = JPNVS*(JPNVS-1)/2 + 1
      DO JB = JPNVS-1 , 1 , -1
        WRITE (NULOUT,1072) NINT(REF_STAT(JB,1)*.01),
     &                      (ETEOST(J0-J1)/RG,J1=1,JPNVS-JB)
        J0 = J0 - JPNVS + JB
      ENDDO
      WRITE (NULOUT,1073) (ETEOHU(J1),J1=1,3)
C
1001  FORMAT(//,38X,53('*'),/,38X,'*   ECARTS-TYPES D''ERREURS D''OBS',
     &       'ERVATION UTILISES   *',/,38X,53('*'),//,'  Unites :   ',
     &       'niveaux pression        en hPa',/,'  ------     geopot',
     &       'entiel            en m',/,'             temperature   ',
     &       '          en degres',/,'             vent             ',
     &       '       en m/s',/,'             humidite relative      ',
     &       ' de 0 a 1',/,'             epaisseur de couche     en m',
     &       /,'             SST                     en degres',//
     &       '  Definition du modele statistique de reference ',/,2X,
     &       45('-'),//,' pression   sigma phi   sigma t  sigma uv   ',
     &       '  kp      portee',/)
1002  FORMAT(F9.0,1X,4F10.2,3X,F8.0)
     &
C
1010  FORMAT(//'  Messages SYNOP, SHIP, etc...   (NSYNOP)',/,
     &         '  ----------------------------',/)
1011  FORMAT(30X,'Z        T        u/v      Hu       SST')
1012  FORMAT('       SYNOP           ',4F9.2)
1013  FORMAT('        SHIP           ',5F9.2)
C
1020  FORMAT(//,'  Messages AIREP   (NAIREP)',/,'  --------------',/)
1021  FORMAT(' pression en hPa  1000   950   900   850   800   700',
     &       '   600   500   400   300   250   200   150   100    ',
     &       '70    50    30    20    10',/,
     &       '      u/v        ',19F6.2)
1022  FORMAT('       T         ',19F6.2)
C
1030  FORMAT(//,'  Messages SATOB   (NSATOB)   u/v',/,'  ------------',
     &       '--',//,' pression en hPa  1000   950   900   850   ',
     &       '800   700   600   500   400   300   250   200   150   ',
     &       '100    70    50    30    20    10 ',/)
1031  FORMAT('     METEOSAT    ',19F6.2)
1032  FORMAT('       GOES      ',19F6.2)
1033  FORMAT('  sat. japonais  ',19F6.2)
1034  FORMAT('   sat. indien   ',19F6.2)
1035  FORMAT('   autres sat.   ',19F6.2)
C
1040  FORMAT(//,'  Messages DRIBU  (NDRIBU)',/,'  --------------')
1041  FORMAT(/,30X,'Z        T       u/v      SST',/,
     &       '       DRIBU           ',4F9.2)
C
1050  FORMAT(//,'  Messages TEMP   (NTEMP)',/,'  -------------',//,
     &       ' pression en hPa  1000   950   900   850   800   700',
     &       '   600   500   400   300   250   200   150   100    70',
     &       '    50    30    20    10',/)
1051  FORMAT('       Z         ',19F6.2)
1052  FORMAT('       T         ',19F6.2)
1053  FORMAT('      u/v        ',19F6.2)
1054  FORMAT(/,'   couches en hPa    sol   1000/950   950/900   900/',
     &       '850   850/800   800/700   700/600   600/500   500/400 ',
     &       '  400/300  aut. niv.',//,'       Hu     ',10F10.2,
     &       '     0.14 ')
C
1060  FORMAT(//,'  Messages PILOT   (NPILOT)',/,'  --------------',//,
     &       ' pression en hPa  1000   950   900   850   800   700',
     &       '   600   500   400   300   250   200   150   100    70 ',
     &       '   50    30    20    10',/)
1061  FORMAT('      u/v        ',19F6.2)
C
1070  FORMAT(//,'  Messages SATEM  (NSATEM)',/,'  -------------- ',/)
1071  FORMAT(4X,19I4)
1072  FORMAT(I4,19F4.0)
1073  FORMAT(/,'      humidite ',/,'      -------- ',//,
     &       ' 1000/700   700/500   500/300 ',/,3(F8.2,2X),/)
C
C--------------------------------------------------------------------
C
C  - 11 -  fin du sous-programme
C          ---------------------
C
1100  CONTINUE
C
      RETURN
      END
