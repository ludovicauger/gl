      SUBROUTINE BATOR_INIT

!-------------------------------------------------------------------
!  Modifications 
!
!  20/05/1999 : Puech D. : CY20 : NO1DVLV=43 (40)  NO1DVVA=7 (5)
!  20/07/1999 : Puech D. : mise a jour partie opt. loco pour tovs
!  29/07/1999 : Puech D. : init NCD1SOH   NCD1IS -> NCD1NIS
!  04/08/1999 : Puech D. : init NCD1NAT (atovs)
!      introduction LATPASS, LAT1DVA, LAT1DSL, LAT1DUL, LATBICO
!  27/10/1999 : Ph. Caille  util. TEMPDROPs, EUROPROFILs et PROFILERs
!  07/12/1999 : Ph. Caille  util. PILOTMOBILs
!  21/02/2000 : Puech D. : modif ECTERO airep/tempe, temp/tempe
!  28/02/2001 : Ph. Caille  util. TOVSHIRS, TOVSMSU, TOVSAMSUA et SSMI
!  01/08/2001 : Ph. Caille  util. RADOMEH
!-------------------------------------------------------------------

!  - 0 -  declaration et initialisations des variables
!         --------------------------------------------

      IMPLICIT LOGICAL(L)

#include "bator_pardimo.h"
#include "bator_yomddrp.h"
#include "bator_yomlwp.h"
#include "bator_yompin.h"
#include "bator_yomtomv.h"
#include "bator_yomatms.h"
#include "bator_nadirs.h"
#include "bator_nanbob.h"
#include "bator_yomdirs.h"
#include "bator_yomnbob.h"
#include "bator_yomcsts.h"
#include "bator_yomsigo.h"

      REAL*8   ZUN
      REAL     ZCOEF(5)

#include "bator_yomfonc.h"

      ZUN = 1.

!--------------------------------------------------------------------

!  - 1 -  initialisation de la NAMELIST NADIRS
!         ------------------------------------

      LMODAI     = .FALSE.
      LINCRE     = .TRUE.
      NRESUPD    = 3
      NODEPT     = 0

      LTOVSOH    = .TRUE.
      LTOPASS    = .TRUE.
      LTO1DVA    = .TRUE.
      LTO1DSL    = .TRUE.
      LTO1DUL    = .TRUE.
      LTOBICO    = .TRUE.

      LATOVOH    = .TRUE.
      LATPASS    = .TRUE.
      LAT1DVA    = .FALSE.
      LAT1DSL    = .FALSE.
      LAT1DUL    = .FALSE.
      LATBICO    = .TRUE.

      LSSMIOH    = .TRUE.
      LSSPASS    = .TRUE.
      LSS1DVA    = .TRUE.
      LSS1DSL    = .TRUE.
      LSS1DUL    = .TRUE.

      LMODPRF    = .FALSE.
      LMPSYNOP   = .FALSE.
      LMPAIREP   = .FALSE.
      LMPSATOB   = .FALSE.
      LMPDRIBU   = .FALSE.
      LMPTEMP    = .FALSE.
      LMPPILOT   = .FALSE.
      LMPSATEM   = .FALSE.
      LMPPAOB    = .FALSE.
      LMPSCATT   = .FALSE.
      LMPRRAWR   = .FALSE.

      LPBDATSTOP =  .TRUE.
      NCTRDAT    = 1960111619

!--------------------------------------------------------------------

!  - 2 -  lecture de la NAMELIST NADIRS
!         -----------------------------

      NULNAM = 14
      NULOUT = 6

      OPEN (NULNAM,FILE='NAMELIST',STATUS='OLD',FORM='FORMATTED')
      READ (NULNAM,NADIRS,ERR=201,END=203)
      CLOSE (NULNAM)
      GOTO 205

 201  WRITE (NULOUT,202)
 202  FORMAT(/,' erreur lecture NADIRS ',/)
      STOP

 203  WRITE (NULOUT,204)
 204  FORMAT(/,' fin de fichier sans NADIRS ',/)
      STOP

!  forcage temporaire des variables suivantes
!  ------------------------------------------

 205  LMODPRF   = .FALSE.
      LMPSYNOP  = .FALSE.
      LMPAIREP  = .FALSE.
      LMPSATOB  = .FALSE.
      LMPDRIBU  = .FALSE.
      LMPTEMP   = .FALSE.
      LMPPILOT  = .FALSE.
      LMPSATEM  = .FALSE.
      LMPPAOB   = .FALSE.
      LMPSCATT  = .FALSE.
      LMPRRAWR  = .FALSE.

!--------------------------------------------------------------------

!  - 3 -  initialisation comdeck YOMDDRP
!         ------------------------------

      NLENCD1  = 3072
      NLEND1I  = 1024
      NLEND1C  = 1024
      NLEND1R  = 1024

      NCD1LN   =   1
      NCD1NIS  =   2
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
      NCD1NAT  =  40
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
      NCD11DLA =  78
      NCD11DVA =  79
      NCD11DSA =  80
      NCD1SOH  =  81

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

      NLENCD2  = 3072
      NLEND2I  = 1024
      NLEND2C  = 1024
      NLEND2R  = 1024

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

      NINTESC  =    1
      NREALSC  =    2
      NCHARSC  =    3

!--------------------------------------------------------------------

!  - 4 -  initialisation comdeck YOMTOMV
!         ------------------------------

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

!  initialisation des codes de messages

      NSRSCD   =   11
      NATSCD   =   14
      NSYNOR   =   15
      NRADOH   =   16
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
      NTYPHO   =  181
      NSCAT1   =    8
      NSCAT2   =  122
      NSCAT3   =  123
      NRARA1   =    1

      NPRESVC  =    1
      NHEIGVC  =    2
      NTOVCVC  =    3
      NSCACVC  =    4

!                         1   2   3   4   5   6   7   8   9  10
!                       ----------------------------------------
      NVNUMB(  1: 10)=(/  3,  4,  1, 57, 29,  9, 58,  2, 59, 39 /)
      NVNUMB( 11: 20)=(/ 40, 11, 30, 60, 61, 62, 63, 64, 65, 66 /)
      NVNUMB( 21: 30)=(/ 67, 68, 69, 70, 71, 72, 73, 74, 75, 76 /)
      NVNUMB( 31: 40)=(/ 77, 78, 79, 80, 81, 82, 83, 84, 85, 86 /)
      NVNUMB( 41: 50)=(/ 87, 88, 89, 90, 91, 92,110,111,112,119 /)
      NVNUMB( 51: 60)=(/120,121,122,  5,  6, 41, 42, 19,200,123 /)
      NVNUMB( 61: 68)=(/124,125,  7,126,127,  8, 56,130         /)

!--------------------------------------------------------------------

!  - 5 -  initialisation comdeck YOMLWP
!         -----------------------------

      NCMLBO_OLD = 27

!  - 5.1 -  partie fixe loco
!           ----------------

      NLNFHI = 28
      NLNFHC = 8
      NLNFHR = 6
      NCMFHL = NLNFHI + NLNFHR + NLNFHC  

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

      NCMSID   =   29
      NCMSID2  =   30
      NCMSID3  =   31
      NCMSID4  =   32
      NCMSID5  =   33
      NCMSID6  =   34
      NCMSID7  =   35
      NCMSID8  =   36

      NCMLAT   =   37
      NCMLON   =   38
      NCMALT   =   39
      NCMMOR   =   40
      NCMTLA   =   41
      NCMTLO   =   42
      
!  - 5.2 -  partie optionnelle de la loco
!           -----------------------------

      DO JTM=1,JPNXBDM
        DO JTO=1,JPNOTP
          NCMOHL(JTM,JTO)  = 2
          NCMOHIL(JTM,JTO) = 2
        ENDDO
      ENDDO

      NCMINS   = 1  
      NCMREV2  = 2

!  - 5.2.1 -  NGTHR1/NGTHR2
!             -------------

      I_ACTUEL = 2

      IF ( LTOVSOH ) THEN
        NO1DVLV  = 43
        NO1DVVA  =  7
        NO1DVSLV = 16

        IF ( LTOPASS ) THEN
          NCMOHL(NGTHR1,NSATEM) = NCMOHL(NGTHR1,NSATEM) + 15
          NCMOHL(NGTHR2,NSATEM) = NCMOHL(NGTHR2,NSATEM) + 15

          NCMSOE    = I_ACTUEL + 1	
          NCMCHU    = I_ACTUEL + 2	
          NCMDPT    = I_ACTUEL + 3	
          NCMSLC    = I_ACTUEL + 4	
          NCMVS1    = I_ACTUEL + 5	
          NCMOZO    = I_ACTUEL + 6	
          NCMVS2    = I_ACTUEL + 7
          NCMPP1    = I_ACTUEL + 8
          NCMCLC    = I_ACTUEL + 9
          NCMVS3    = I_ACTUEL + 10
          NCMLSQ    = I_ACTUEL + 11
          NCMHLS    = I_ACTUEL + 12
          NCMSKT    = I_ACTUEL + 13
          NCMPP2    = I_ACTUEL + 14
          NCMVS4    = I_ACTUEL + 15

          I_ACTUEL  = I_ACTUEL + 15
        ENDIF

        IF ( LTO1DVA ) THEN
          NCMOHL(NGTHR1,NSATEM) = NCMOHL(NGTHR1,NSATEM) + 7
          NCMOHL(NGTHR2,NSATEM) = NCMOHL(NGTHR2,NSATEM) + 7

          NCM1DIT   = I_ACTUEL + 1
          NCM1DER   = I_ACTUEL + 2
          NCM1DCU   = I_ACTUEL + 3
          NCM1DCU1  = I_ACTUEL + 4
          NCM1DPF   = I_ACTUEL + 5
          NCM11DIN  = I_ACTUEL + 6
          NCM11DFI  = I_ACTUEL + 7

          I_ACTUEL  = I_ACTUEL + 7
        ENDIF

        NCM11DS = I_ACTUEL + 1

        IF ( LTO1DSL ) THEN
          NCMOHL(NGTHR1,NSATEM) = NCMOHL(NGTHR1,NSATEM) + NO1DVSLV
          NCMOHL(NGTHR2,NSATEM) = NCMOHL(NGTHR2,NSATEM) + NO1DVSLV

          NCM1DBP   =  1
          NCM1DBST  =  3
          NCM1DB2T  =  5
          NCM1DB2Q  =  7
          NCM1DBME  =  9
          NCM1DBTO  = 11
          NCM1DBCP  = 13
          NCM1DBCA  = 15

          NCM1DAP   =  2
          NCM1DAST  =  4
          NCM1DA2T  =  6
          NCM1DA2Q  =  8
          NCM1DAME  = 10
          NCM1DATO  = 12
          NCM1DACP  = 14
          NCM1DACA  = 16

          I_ACTUEL  = I_ACTUEL + NO1DVSLV
        ENDIF

        NCM11DL = I_ACTUEL + 1

        IF ( LTO1DUL ) THEN
          NCMOHL(NGTHR1,NSATEM) = NCMOHL(NGTHR1,NSATEM)+NO1DVLV*NO1DVVA
          NCMOHL(NGTHR2,NSATEM) = NCMOHL(NGTHR2,NSATEM)+NO1DVLV*NO1DVVA

          NCM1DVP   =  1
          NCM1DVT1  =  2
          NCM1DVT2  =  3
          NCM1DVQ1  =  4
          NCM1DVQ2  =  5

          I_ACTUEL  = I_ACTUEL + NO1DVLV*NO1DVVA
        ENDIF

        IF ( LTOBICO ) THEN
          NCMOHL(NGTHR1,NSATEM) = NCMOHL(NGTHR1,NSATEM) + 16
          NCMOHL(NGTHR2,NSATEM) = NCMOHL(NGTHR2,NSATEM) + 16

          NCM1BCP1  = I_ACTUEL +  1
          NCM1BCP2  = I_ACTUEL +  2
          NCM1BCP3  = I_ACTUEL +  3
          NCM1BCP4  = I_ACTUEL +  4
          NCM1BCP5  = I_ACTUEL +  5
          NCM1BCP6  = I_ACTUEL +  6
          NCM1BCP7  = I_ACTUEL +  7
          NCM1BCP8  = I_ACTUEL +  8
          NCM1BCP9  = I_ACTUEL +  9
          NCM1BCP10 = I_ACTUEL + 10
          NCM1BCP11 = I_ACTUEL + 11
          NCM1BCP12 = I_ACTUEL + 12
          NCM1BCP13 = I_ACTUEL + 13
          NCM1BCP14 = I_ACTUEL + 14
          NCM1BCP15 = I_ACTUEL + 15
          NCM1BCP16 = I_ACTUEL + 16

          I_ACTUEL  = I_ACTUEL + 16
        ENDIF
      ENDIF


!  - 5.2.2 -  NGTHRB
!             ------

      I_ACTUEL = 2

      IF ( LATOVOH ) THEN
        NO1DVLVA  =   43   
        NO1DVVAA  =    7
        NO1DVSLVA =   16

        IF ( LATPASS ) THEN
          NCMOHL(NGTHRB,NSATEM) = NCMOHL(NGTHRB,NSATEM) + 15

          NCMSSIA   = I_ACTUEL +  1
          NCMSCLA   = I_ACTUEL +  2
          NCMFOVA   = I_ACTUEL +  3
          NCMSTHA   = I_ACTUEL +  4
          NCMSAZA   = I_ACTUEL +  5
          NCMSABA   = I_ACTUEL +  6
          NCMSOZA   = I_ACTUEL +  7
          NCMSOBA   = I_ACTUEL +  8
          NCMCLCA   = I_ACTUEL +  9
          NCMVS3A   = I_ACTUEL + 10
          NCMLSQA   = I_ACTUEL + 11
          NCMHLSA   = I_ACTUEL + 12
          NCMSKTA   = I_ACTUEL + 13
          NCMPP2A   = I_ACTUEL + 14
          NCMVS4A   = I_ACTUEL + 15

          I_ACTUEL  = I_ACTUEL + 15
        ENDIF

        IF ( LAT1DVA ) THEN
          NCMOHL(NGTHRB,NSATEM) = NCMOHL(NGTHRB,NSATEM) + 7

          NCM1DITA  = I_ACTUEL + 1
          NCM1DERA  = I_ACTUEL + 2
          NCM1DCUA  = I_ACTUEL + 3
          NCM1DCU1A = I_ACTUEL + 4
          NCM1DPFA  = I_ACTUEL + 5
          NCM11DINA = I_ACTUEL + 6
          NCM11DFIA = I_ACTUEL + 7

          I_ACTUEL  = I_ACTUEL + 7
        ENDIF

        NCM11DSA = I_ACTUEL + 1

        IF ( LAT1DSL ) THEN
          NCMOHL(NGTHRB,NSATEM) = NCMOHL(NGTHRB,NSATEM) + NO1DVSLVA

          NCM1DBPA  =    1
          NCM1DBSTA =    3
          NCM1DB2TA =    5
          NCM1DB2QA =    7
          NCM1DBMEA =    9
          NCM1DBTOA =   11
          NCM1DBCPA =   13
          NCM1DBCAA =   15

          NCM1DAPA  =    2
          NCM1DASTA =    4
          NCM1DA2TA =    6
          NCM1DA2QA =    8
          NCM1DAMEA =   10
          NCM1DATOA =   12
          NCM1DACPA =   14
          NCM1DACAA =   16

          I_ACTUEL  = I_ACTUEL + NO1DVSLVA
        ENDIF

        NCM11DLA = I_ACTUEL + 1

        IF ( LAT1DUL ) THEN
          NCMOHL(NGTHRB,NSATEM) = 
     &          NCMOHL(NGTHRB,NSATEM) + NO1DVVAA*NO1DVLVA

          NCM1DVPA  =  1
          NCM1DVT1A =  2
          NCM1DVT2A =  3
          NCM1DVQ1A =  4
          NCM1DVQ2A =  5
          NCM1DVO1A =  6
          NCM1DVO2A =  7

          I_ACTUEL = I_ACTUEL + NO1DVVAA*NO1DVLVA
        ENDIF

        IF ( LATBICO ) THEN
          NCMOHL(NGTHRB,NSATEM) = NCMOHL(NGTHRB,NSATEM) + 16

          NCM1BCP1A  = I_ACTUEL +  1
          NCM1BCP2A  = I_ACTUEL +  2
          NCM1BCP3A  = I_ACTUEL +  3
          NCM1BCP4A  = I_ACTUEL +  4
          NCM1BCP5A  = I_ACTUEL +  5
          NCM1BCP6A  = I_ACTUEL +  6
          NCM1BCP7A  = I_ACTUEL +  7
          NCM1BCP8A  = I_ACTUEL +  8
          NCM1BCP9A  = I_ACTUEL +  9
          NCM1BCP10A = I_ACTUEL + 10
          NCM1BCP11A = I_ACTUEL + 11
          NCM1BCP12A = I_ACTUEL + 12
          NCM1BCP13A = I_ACTUEL + 13
          NCM1BCP14A = I_ACTUEL + 14
          NCM1BCP15A = I_ACTUEL + 15
          NCM1BCP16A = I_ACTUEL + 16

          I_ACTUEL = I_ACTUEL + 16
        ENDIF

        IF ( LINCRE ) THEN
          NCMOHL(NGTHRB,NSATEM) = NCMOHL(NGTHRB,NSATEM) + NRESUPD
        ELSE
          NCMOHL(NGTHRB,NSATEM) = NCMOHL(NGTHRB,NSATEM) + 1
        ENDIF
      ENDIF

!  - 5.2.3 -  NSSMI
!             -----

      I_ACTUEL = 2

      IF ( LSSMIOH ) THEN
        NO1DSLVS = 15
        NO1DVLVS = 40
        NO1DVVAS = 7

        NCMOHL(NSSMI,NSATEM) = NCMOHL(NSSMI,NSATEM) + 6

        NCMORNO  = I_ACTUEL + 1
        NCMSLNO  = I_ACTUEL + 2
        NCMPNAS  = I_ACTUEL + 3
        NCMTOS   = I_ACTUEL + 4
        NCMVSG   = I_ACTUEL + 5
        NCMZAN   = I_ACTUEL + 6

        I_ACTUEL = I_ACTUEL + 6

        IF ( LSSPASS ) THEN
          NCMOHL(NSSMI,NSATEM) = NCMOHL(NSSMI,NSATEM) + 27

          NCME1LA  = I_ACTUEL +  1
          NCME1LO  = I_ACTUEL +  2
          NCME1TQ  = I_ACTUEL +  3
          NCME1DA  = I_ACTUEL +  4
          NCME1TI  = I_ACTUEL +  5
          NCME1TS  = I_ACTUEL +  6
          NCME1VS  = I_ACTUEL +  7
          NCME1BT1 = I_ACTUEL +  8
          NCME1BT2 = I_ACTUEL +  9
      
          NCME2LA  = I_ACTUEL + 10
          NCME2LO  = I_ACTUEL + 11
          NCME2TQ  = I_ACTUEL + 12
          NCME2DA  = I_ACTUEL + 13
          NCME2TI  = I_ACTUEL + 14
          NCME2TS  = I_ACTUEL + 15
          NCME2VS  = I_ACTUEL + 16
          NCME2BT1 = I_ACTUEL + 17
          NCME2BT2 = I_ACTUEL + 18
 
          NCME3LA  = I_ACTUEL + 19
          NCME3LO  = I_ACTUEL + 20
          NCME3TQ  = I_ACTUEL + 21
          NCME3DA  = I_ACTUEL + 22
          NCME3TI  = I_ACTUEL + 23
          NCME3TS  = I_ACTUEL + 24
          NCME3VS  = I_ACTUEL + 25
          NCME3BT1 = I_ACTUEL + 26
          NCME3BT2 = I_ACTUEL + 27

          I_ACTUEL = I_ACTUEL + 27
        ENDIF

        IF ( LSS1DVA ) THEN
          NCMOHL(NSSMI,NSATEM) = NCMOHL(NSSMI,NSATEM) + 14

          NCMSSMST = I_ACTUEL + 1
          NCM1DSTQ = I_ACTUEL + 2
          NCM1DNIT = I_ACTUEL + 3
          NCM1DFIN = I_ACTUEL + 4
          NCMIES   = I_ACTUEL + 5
          NCMSSISI = I_ACTUEL + 6
          NCM1DERR = I_ACTUEL + 7
          NCMSSERR = I_ACTUEL + 8
          NCM1DREP = I_ACTUEL + 9
          NCM1DREW = I_ACTUEL + 10
          NCM1DREC = I_ACTUEL + 11
          NCMIEREP = I_ACTUEL + 12
          NCMIEREW = I_ACTUEL + 13
          NCMIEREC = I_ACTUEL + 14

          I_ACTUEL = I_ACTUEL + 14
        ENDIF

        NCM11DSS = I_ACTUEL + 1

        IF ( LSS1DSL ) THEN
          NCMOHL(NSSMI,NSATEM) = NCMOHL(NSSMI,NSATEM) + NO1DSLVS

          NCM1BPS  =  1
          NCM1BSTS =  2
          NCM1B2TS =  3
          NCM1B2QS =  4
          NCM1BPWS =  6
          NCM1BCLS =  9
          NCM1BSUS = 12
          NCM1BSVS = 13

          NCM1A2QS =  5
          NCM1APWS =  7
          NCM1ACLS = 10
          NCM1ASWS = 14

          NCMSIPWS =  8
          NCMSICLS = 11
          NCMSISWS = 15

          I_ACTUEL = I_ACTUEL + NO1DSLVS
        ENDIF  

        NCM11DLS = I_ACTUEL + 1

        IF ( LSS1DUL ) THEN
          NCMOHL(NSSMI,NSATEM) = 
     &         NCMOHL(NSSMI,NSATEM) + NO1DVLVS*NO1DVVAS

          NCM1DVPS =  1
          NCM1DVBT =  2
          NCM1DVAT =  3
          NCM1DVBQ =  4
          NCM1DVAQ =  5
          NCM1DVBC =  6
          NCM1DVAC =  7

          I_ACTUEL = I_ACTUEL + NO1DVLVS*NO1DVVAS
        ENDIF  
      ENDIF

!  - 5.3 -  partie fixe du wagon
!           --------------------

      NCMVNM   =    1
      NCMVCO   =    2
      NCMRDFL  =    3
      NCMFLG   =    4
      NCMDSTA  =    5
      NCMDEV1  =    6
      NCMDBLE  =    7
      NCMESQN  =    8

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

      NCMRBVC  =    1
      NCMRBPIO =    1
      NCMRBOE  =    2

!------ wagon --------------

! partie fixe du wagon

      NLNFBI = 8
      NLNFBC = 0
      NLNFBR = 12
      NCMFBL = NLNFBI + NLNFBR + NLNFBC

! partie du wagon dependante de l'experience

      NLNRBI = 1
      NLNRBC = 0
      NLNRBR = 2
      NCMRBL = NLNRBI + NLNRBR + NLNRBC

! partie du wagon dependante de l'obs

      NLNOBI(:) = 0
      NLNOBC(:) = 0
      NLNOBR(:) = 0

      NLNOBI(NSYNOP) = 2
      NLNOBI(NAIREP) = 1
      NLNOBI(NSATOB) = 1
      NLNOBI(NDRIBU) = 1
      NLNOBI(NTEMP ) = 2
      NLNOBI(NPILOT) = 2
      NLNOBI(NSATEM) = 1
      NLNOBI(NSCATT) = 1

      NLNOBR(NTEMP ) = 3
      NLNOBR(NPILOT) = 3
      NLNOBR(NSCATT) = 6

      IF ( LINCRE ) THEN
        NCMRBL   = NCMRBL + NRESUPD*(4+NODEPT)
        NCMRBPIO = NRESUPD*(4+NODEPT) + 1
        NCMRBOE  = NRESUPD*(4+NODEPT) + 2
      ENDIF

      DO JTO=1,JPNOTP
        NCMOBL(JTO) = NLNOBI(JTO) + NLNOBR(JTO) + NLNOBC(JTO)
        NCMLBO(JTO) = NCMFBL + NCMRBL + NCMOBL(JTO)
      ENDDO

!--------------------------------------------------------------------

!  - 6 -  initialisation comdeck YOMPIN
!         -----------------------------

      NCILET   =   12
      NCILBO   =    5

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

      NCIVNM   =    1
      NCIPPP   =    2
      NCIPRL   =    3
      NCIVAR   =    4
      NCIFLG   =    5

!--------------------------------------------------------------------

!  - 7 -  initialisation comdeck YOMCSTS
!         ------------------------------

!  7.1  unites logiques
!       ---------------

      NULOBI   = 11
      NULOBO   = 12
      NULFLN   = 13
      NULCOB   = 15
      NULCOBA  = 16

!  7.2  valeurs manquantes
!       ------------------

      NABSI    = 999999
      RABSI    = 1.7000E+38
      NABSO    = 2147483647
      RABSO    = - NABSO

!  7.3  constantes fondamentales
!       ------------------------

      RPI      = 2. * ASIN(1.)
      RCLUM    = 299792458.
      RHPLA    = 6.6260755E-34
      RKBOL    = 1.380658E-23
      RNAVO    = 6.0221367E+23

!  7.4  constantes astronomiques
!       ------------------------

      RDAY     = 86400.
      REA      = 149597870000.
      REPSM    = 0.409093
!
      RSIYEA   = 365.25 * RDAY * 2. * RPI / 6.283076
      RSIDAY   = RDAY / ( 1. + RDAY/RSIYEA )
      ROMEGA   = 2. * RPI / RSIDAY

!  7.5  constantes relatives a la geoide
!       --------------------------------

      RG       = 9.80665
      RA       = 6371229.
      R1SA     = SNGL(1.D0/DBLE(RA))

!  7.6  constantes radiatives
!       ---------------------

      RSIGMA   = 2. * RPI**5 * RKBOL**4 / ( 15.* RCLUM**2 * RHPLA**3 )
      RI0      = 1370.

!  7.7  constantes thermodynamique, phase gazeuse
!       -----------------------------------------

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

!  7.8  constante thermodynamique, phase liquide
!       ----------------------------------------

      RCW      = 4218.

!  7.9  constante thermodynamique, phase solide
!       ----------------------------------------

      RCS      = 2106.

!  7.10  constantes thermodynamiques, transition de phases
!        -------------------------------------------------

      RTT      = 273.16
      RDT      = 11.82
      RLVTT    = 2.5008E+6
      RLSTT    = 2.8345E+6
      RLVZER   = RLVTT + RTT * (RCW-RCPV)
      RLSZER   = RLSTT + RTT * (RCS-RCPV)
      RLMLT    = RLSTT - RLVTT
      RATM     = 100000.

!  7.11  tension de vapeur saturante
!        ---------------------------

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

!  7.12  autres constantes
!        -----------------

      RDERAD   = RPI / 180.
      RADDEG   = 180. / RPI
      RLOG10   = ALOG(10.)
      RCOEF    = RD * RLOG10 / RG
      REPSILON = 1.E-15

!     CCOEFB(1)  = 'COEF_BIA_202'
!     CCOEFB(2)  = 'COEF_BIA_204'
!     CCOEFB(3)  = 'COEF_BIA_205'
!     CCOEFBA(1) = 'COEF_ANG_202'
!     CCOEFBA(2) = 'COEF_ANG_204'
!     CCOEFBA(3) = 'COEF_ANG_205'

!--------------------------------------------------------------------

!  - 8 -  initialisation comdeck YOMATMS
!         ------------------------------

!  RATMSZ : altitude du changement de gradient vertical de temperature
!  RATMSP : pression a cette altitude
!  RATMST : temperature a cette meme altitude
!  RDTDZ  : gradient vertical de temperature au-dessus de cette altitude

      RATMSZ(1)    =       0.
      RATMSZ(2)    =  11 000.
      RATMSZ(3)    =  20 000.
      RATMSZ(4)    =  32 100.
      RATMSZ(5)    =  47 400.
      RATMSZ(6)    =  51 400.
      RATMSZ(7)    =  71 700.
      RATMSZ(8)    =  85 700.
      RATMSZ(9)    = 100 000.

      RDTDZ(1) = -6.5E-3
      RDTDZ(2) = 0.
      RDTDZ(3) = 1.E-3
      RDTDZ(4) = 2.75E-3
      RDTDZ(5) = 0.
      RDTDZ(6) = -2.75E-3
      RDTDZ(7) = -1.97E-3
      RDTDZ(8) = 0.
      RDTDZ(9) = 0.

      RATMST(1)    = 288.15
      RATMSP(1)    = 101325.

      DO J=1,JPNVAS-1
        ZZDT = RDTDZ(J)
        ZZDZ = RATMSZ(J+1) - RATMSZ(J)
        IF ( ZZDT.NE.0. ) THEN
          RATMST(J+1) = RATMST(J) + ZZDT*ZZDZ
          RATMSP(J+1) = RATMSP(J) *
     &                  (1.+ZZDT*ZZDZ/RATMST(J))**(-RG/RD/ZZDT)
        ELSE
          RATMST(J+1) = RATMST(J)
          RATMSP(J+1) = RATMSP(J) * EXP( -RG/RD/RATMST(J)*ZZDZ )
        ENDIF
      ENDDO

!--------------------------------------------------------------------

!  - 9 -  initialisation comdeck YOMSIGO
!          ------------------------------

!  - 9.1 -  valeurs de reference
!            --------------------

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

      REF_SST = 300000.

!  - 9.2 -  normalisation
!            -------------

      DO JI = 1 , JPNVS
        REF_STAT(JI,2) = RG * REF_STAT(JI,2)
        REF_STAT(JI,5) = 0.5 * (RD*REF_STAT(JI,3) / REF_STAT(JI,2))**2
        REF_STAT(JI,5) = REAL(NINT(REF_STAT(JI,5)*100.)) * 0.01
        REF_STAT(JI,6) = REF_STAT(JI,2) / (REF_STAT(JI,4)*ROMEGA)
        REF_STAT(JI,6) = REAL(NINT(REF_STAT(JI,6)*0.0001)) * 10000.
      ENDDO

!  - 9.3 -  initialisation par defaut
!            -------------------------

      ECTERO = 9999.99
      ETEOST = 9999.99

!  - 9.4 -  alimentation ECTERO        1 = geopotentiel
!            -------------------        2 = temperature
!                                       3 = composante du vent
!                                       4 = humidite relative
!                                       5 = SST
!  SYNOP
!  -----

      ECTERO(NSYNOP,1,1,1) = 8.0 * RG
      ECTERO(NSYNOP,1,2,1) = 1.4
      ECTERO(NSYNOP,1,3,1) = 2.0
      ECTERO(NSYNOP,1,4,1) = 0.1
      ECTERO(NSYNOP,1,5,1) = 1.5

!  SHIP
!  ----

      ECTERO(NSYNOP,2,1,1) = 8.0 * RG
      ECTERO(NSYNOP,2,2,1) = 1.4
      ECTERO(NSYNOP,2,3,1) = 3.0
      ECTERO(NSYNOP,2,4,1) = 0.1
      ECTERO(NSYNOP,2,5,1) = 1.5

!  BUOY
!  ----

      ECTERO(NDRIBU,1,1,1) = 8.0 * RG
      ECTERO(NDRIBU,1,2,1) = 1.4
      ECTERO(NDRIBU,1,3,1) = 3.0
      ECTERO(NDRIBU,1,5,1) = 1.5

!  SATOB    1 METEOSAT
!  -----    2 GOES
!           3 satellite japonais
!           4 satellite indien
!           5 autre

      ZCOEF(1) = 1.1
      ZCOEF(2) = 1.1
      ZCOEF(3) = 1.3
      ZCOEF(4) = 1.4
      ZCOEF(5) = 1.5

      DO J=1,JPNVS
        DO JJ=1,5
          ECTERO(NSATOB,JJ,3,J) = REF_STAT(J,4) * ZCOEF(JJ)
        ENDDO
      ENDDO

!  AIREP
!  ----

!           vent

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

!           temperature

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
      ECTERO(NAIREP,1,2,1:19) = ECTERO(NAIREP,1,2,1:19) / 1.1

!  TEMP
!  ----

!           vent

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

!           temperature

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
      ECTERO(NTEMP,1,2,1:19) = ECTERO(NTEMP,1,2,1:19) / 1.2

!           geopotentiel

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

!           humidite relative

      DO J1 = 1 , JPNVS
        ECTERO(NTEMP,1,4,J1) = 0.12
      ENDDO

!  PILOT
!  -----

      DO J1 = 1 , JPNVS
        ECTERO(NPILOT,1,3,J1) = ECTERO(NTEMP,1,3,J1)
      ENDDO

!  PAOB (CYCLONE via NTYPHO)
!  ----

      ECTERO(NPAOB,2,1,1) = 8.0 * RG

!  - 9.5 -  alimentation ETEOST et ETEOHU
!            -----------------------------

      ZEPST = 1.5
      IJ    = 0

      DO JB = 1 , JPNVS-1
        DO JH = JB+1 , JPNVS
          IJ = IJ + 1
          ETEOST(IJ) = ZEPST * FSIGDZ(REF_STAT(JB,2),REF_STAT(JH,2),
     &       LOG(REF_STAT(JB,1)),LOG(REF_STAT(JH,1)),REF_STAT(JH,5))
        ENDDO
      ENDDO

      ETEOHU(1) = 0.20
      ETEOHU(2) = 0.17
      ETEOHU(3) = 0.14

      ETEOST(1) = 69. * RG
      ETEOST(2) = 32. * RG
      ETEOST(3) = 40. * RG
      ETEOST(4) = 49. * RG
      ETEOST(5) = 23. * RG
      ETEOST(6) = 16. * RG
      ETEOST(7) = 18. * RG

!  - 9.6 -  impression
!            ----------

      ILIMPRIME = 0
      IF ( ILIMPRIME.EQ.0 ) RETURN

      WRITE (NULOUT,1001)

      DO J=1,JPNVS
        WRITE (NULOUT,1002) (REF_STAT(J,JJ),JJ=1,6)
      ENDDO

      WRITE (NULOUT,1010)
      WRITE (NULOUT,1011)
      WRITE (NULOUT,1012) ECTERO(NSYNOP,1,1,1)/RG,
     &                    (ECTERO(NSYNOP,1,JJ,1),JJ=2,4)
      WRITE (NULOUT,1013) ECTERO(NSYNOP,2,1,1)/RG,
     &                    (ECTERO(NSYNOP,2,JJ,1),JJ=2,5)

      WRITE (NULOUT,1020)
      WRITE (NULOUT,1021) (ECTERO(NAIREP,1,3,J1),J1=1,JPNVS)
      WRITE (NULOUT,1022) (ECTERO(NAIREP,1,2,J1),J1=1,JPNVS)

      WRITE (NULOUT,1030)
      WRITE (NULOUT,1031) (ECTERO(NSATOB,1,3,J1),J1=1,JPNVS)
      WRITE (NULOUT,1032) (ECTERO(NSATOB,2,3,J1),J1=1,JPNVS)
      WRITE (NULOUT,1033) (ECTERO(NSATOB,3,3,J1),J1=1,JPNVS)
      WRITE (NULOUT,1034) (ECTERO(NSATOB,4,3,J1),J1=1,JPNVS)
      WRITE (NULOUT,1035) (ECTERO(NSATOB,5,3,J1),J1=1,JPNVS)

      WRITE (NULOUT,1040)
      WRITE (NULOUT,1041) ECTERO(NDRIBU,1,1,1)/RG,
     &                    ECTERO(NDRIBU,1,2,1),ECTERO(NDRIBU,1,3,1),
     &                    ECTERO(NDRIBU,1,5,1)

      WRITE (NULOUT,1050)
      WRITE (NULOUT,1051) (ECTERO(NTEMP,1,1,J1)/RG,J1=1,JPNVS)
      WRITE (NULOUT,1052) (ECTERO(NTEMP,1,2,J1),J1=1,JPNVS)
      WRITE (NULOUT,1053) (ECTERO(NTEMP,1,3,J1),J1=1,JPNVS)
      WRITE (NULOUT,1054) (ECTERO(NTEMP,1,4,J1),J1=1,10)

      WRITE (NULOUT,1060)
      WRITE (NULOUT,1061) (ECTERO(NPILOT,1,3,J1),J1=1,JPNVS)

      WRITE(NULOUT,1070)
      WRITE(NULOUT,1071) (NINT(REF_STAT(J,1)*.01),J=JPNVS,2,-1)

      J0 = JPNVS*(JPNVS-1)/2 + 1
      DO JB = JPNVS-1 , 1 , -1
        WRITE (NULOUT,1072) NINT(REF_STAT(JB,1)*.01),
     &                      (ETEOST(J0-J1)/RG,J1=1,JPNVS-JB)
        J0 = J0 - JPNVS + JB
      ENDDO
      WRITE (NULOUT,1073) (ETEOHU(J1),J1=1,3)

      WRITE (NULOUT,1080)
      WRITE (NULOUT,1081) ECTERO(NPAOB,2,1,1)

!--------------------------------------------------------------------

!  - 10 -  formats
!          -------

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
1010  FORMAT(//'  Messages SYNOP, SHIP, etc...   (NSYNOP)',/,
     &         '  ----------------------------',/)
1011  FORMAT(30X,'Z        T        u/v      Hu       SST')
1012  FORMAT('       SYNOP           ',4F9.2)
1013  FORMAT('        SHIP           ',5F9.2)
1020  FORMAT(//,'  Messages AIREP   (NAIREP)',/,'  --------------',/)
1021  FORMAT(' pression en hPa  1000   950   900   850   800   700',
     &       '   600   500   400   300   250   200   150   100    ',
     &       '70    50    30    20    10',/,
     &       '      u/v        ',19F6.2)
1022  FORMAT('       T         ',19F6.2)
1030  FORMAT(//,'  Messages SATOB   (NSATOB)   u/v',/,'  ------------',
     &       '--',//,' pression en hPa  1000   950   900   850   ',
     &       '800   700   600   500   400   300   250   200   150   ',
     &       '100    70    50    30    20    10 ',/)
1031  FORMAT('     METEOSAT    ',19F6.2)
1032  FORMAT('       GOES      ',19F6.2)
1033  FORMAT('  sat. japonais  ',19F6.2)
1034  FORMAT('   sat. indien   ',19F6.2)
1035  FORMAT('   autres sat.   ',19F6.2)
1040  FORMAT(//,'  Messages DRIBU  (NDRIBU)',/,'  --------------')
1041  FORMAT(/,30X,'Z        T       u/v      SST',/,
     &       '       DRIBU           ',4F9.2)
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
1060  FORMAT(//,'  Messages PILOT   (NPILOT)',/,'  --------------',//,
     &       ' pression en hPa  1000   950   900   850   800   700',
     &       '   600   500   400   300   250   200   150   100    70 ',
     &       '   50    30    20    10',/)
1061  FORMAT('      u/v        ',19F6.2)

1070  FORMAT(//,'  Messages SATEM  (NSATEM)',/,'  -------------- ',/)
1071  FORMAT(4X,19I4)
1072  FORMAT(I4,19F4.0)
1073  FORMAT(/,'      humidite ',/,'      -------- ',//,
     &       ' 1000/700   700/500   500/300 ',/,3(F8.2,2X),/)

1080  FORMAT(//,'  Messages PAOB  (NPAOB)',/,'  -------------- ',/,
     &       30X,'Z')
1081  FORMAT('       CYCLONE         ',F9.2)
!--------------------------------------------------------------------

!  - 11 -  fin du sous-programme
!          ---------------------

      RETURN
      END             
