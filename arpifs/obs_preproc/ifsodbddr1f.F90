SUBROUTINE IFSODBDDR1F(KSLOT  ,&
 & KCMDDR1,&
 & KNDATRE,KMXDRL ,KMXCRL ,KNOOBS ,&
 & KNOSYNO,KNOAIRE,KNOSATO,KNODRIB,&
 & KNOTEMP,KNOPILO,KNOSTNR,KNOSTRA,KNOSTRAA,&
 & KNOPAOB,KNOSCAT,KNOLIMB,KNOSSMI,KNOREO3,&
 & KCMALEN                                  )  

!**** SUBROUTINE IFSODBDDR1F - FULL MODIFICATION OF ODB FIRST DDR

!        D. VASILJEVIC     ECMWF    30/08/1994

!     PURPOSE
!     -------

!        FULL MODIFICATION OF ODB FIRST DDR

!**   INTERFACE
!     ---------

!        CALL IFSODBDDR1F(KSLOT  ,
!                         KCMDDR1,
!                         KNDATRE,KMXDRL ,KMXCRL ,KNOOBS ,
!                         KNOSYNO,KNOAIRE,KNOSATO,KNODRIB,
!                         KNOTEMP,KNOPILO,KNOSTNR,KNOSTRA,KNOSTRAA,
!                         KNOPAOB,KNOSCAT,KNOLIMB,KNOSSMI,KNOREO3,
!                         KCMALEN                                  )
!     WHERE:
!           KSLOT   = TIME SLOT INDEX
!           KCMDDR1 = ODB DDR1
!           KNDATRE =
!           KMXDRL  =
!           KMXCRL  =
!           KNOOBS  =
!           KNOSYNO = NO. OF SYNOPS
!           KNOAIRE = NO. OF AIREPS
!           KNOSATO = NO. OF SATOBS
!           KNODRIB = NO. OF DRIBUS
!           KNOTEMP = NO. OF TEMPS
!           KNOPILO = NO. OF PILOTS
!           KNOSTNR = NO. OF SATEMS (NON-RADIANCE)
!           KNOSTRA = NO. OF SATEMS (TOVS RADIANCE)
!           KNOSTRAA= NO. OF SATEMS (LEVEL-1C/GEOS RADIANCE)
!           KNOPAOB = NO. OF PAOBS
!           KNOSCAT = NO. OF SCATS
!           KNOLIMB = NO. OF LIMB OBS
!           KNOSSMI = NO. OF SSMIs/TRMMs
!           KNOREO3 = NO. OF RETRIEVED OZONE LAYER OBS.
!           KCMALEN =

!        IFSODBDDR1F IS CALLED BY OBADAT

!     METHOD
!     ------

!        ODB FIRST DDR IS MODIFIED

!     EXTERNALS
!     ---------

!     MODIFICATIONS
!     -------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        Niels Bormann 23-Dec-2004 RARAD becomes LIMB

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCMA
USE YOMCMDDR
USE YOMMKODB
USE YOMANCS  , ONLY : NMDI     ,NMINPHOU ,&
 & NSECPMIN ,NDAYFINH   
USE YOMCT0   , ONLY : LSCREEN, LCANARI
USE YOMLUN   , ONLY : NULOUT

!-----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSLOT 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KCMDDR1(NMXDCL) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNDATRE 
INTEGER(KIND=JPIM),INTENT(IN)    :: KMXDRL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KMXCRL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNOOBS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNOSYNO 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNOAIRE 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNOSATO 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNODRIB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNOTEMP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNOPILO 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNOSTNR 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNOSTRA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNOSTRAA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNOPAOB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNOSCAT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNOLIMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNOSSMI 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNOREO3 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCMALEN 

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: itime(8)

INTEGER(KIND=JPIM) ::   JRES, JPR

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('IFSODBDDR1F',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------

WRITE(NULOUT,FMT='('' ***  IFSODBDDR1F ***'')')
WRITE(NULOUT,'('' '',5(i10,1x))') KSLOT  ,&
 & KNDATRE,KMXDRL ,KMXCRL ,KNOOBS  
WRITE(NULOUT,'('' '',14(i5,1x))') KNOSYNO,KNOAIRE,KNOSATO,KNODRIB,&
 & KNOTEMP,KNOPILO,KNOSTNR,KNOSTRA,KNOSTRAA,&
 & KNOPAOB,KNOSCAT,KNOLIMB,KNOSSMI,KNOREO3  
WRITE(NULOUT,'('' '',i10)') KCMALEN 

WRITE (NULOUT,'('' ddr 1 in '')')
DO JPR = 1 , 1024
  WRITE (NULOUT,'('' '',i4,1x,i10)') JPR,KCMDDR1(JPR)
ENDDO

!                 FIRST ODB DDR FORMAT (INTEGER SECTION)
!                 --------------------------------------

!*          1.2   NO. OF NON INTEGER SECTIONS; NOT GOOD (=0)

KCMDDR1(NCD1NIS)=  2

!*          1.3   TYPE OF FIRST NON INTERGER SECTION; NOT GOOD (=0)

KCMDDR1(NCD1TF )=  2

!*          1.4   TYPE OF SECOND NON INTERGER SECTION; NOT GOOD (=0)

KCMDDR1(NCD1TS )=  3

!*          1.5   LEN. OF INTERGER SECTION; NOT GOOD (=0)

KCMDDR1(NCD1IL )=  NLEND1I  ! (=1024)

!*          1.6   LEN. OF FIRST NON INTERGER SECTION; NOT GOOD (=0)

KCMDDR1(NCD1LFS)=  NLEND1R  ! (=1024)

!*          1.7   LEN. OF SECOND NON INTERGER SECTION; NOT GOOD (=0)

KCMDDR1(NCD1LSS)=  NLEND1C  ! (=1024)

!*          1.8   LEN. OF NEXT DDR; NOT GOOD  (=0)

KCMDDR1(NCD1NL )=  NLENCD2 ! (=3072)

!*          1.9   CREATION TIME; LOOKS OK

!--   Thanks to a hint provided by Jean-Francois Estrade (Wed, 24 Sep 97 16:24)
CALL DATE_AND_TIME (values=ITIME)

!*          1.13  NO. OF SEC. PER TIME UNIT; NOT GOOD (=0)

KCMDDR1(NCD1NS )=  NSECPMIN ! (=60)

!*          1.14  LEN. OF OBS. PERIOD IN TIME UNITS; NOT GOOD (=0)

IF(LSCREEN) THEN
  IF(L3DVAR)    THEN                         !
    KCMDDR1(NCD1OP )=  NDAYFINH * NMINPHOU   !
  ELSE                                       !  TO BE DEALT WITH (not right)
    KCMDDR1(NCD1OP )=  N4DMIN                !
  ENDIF                                      !
ENDIF

!*          1.16  NO. OF PERFORMED UPDATES

KCMDDR1(NCD1NUP)= -1
IF(.NOT.LSCREEN) THEN
  KCMDDR1(NCD1NUP)= 0
ENDIF

!*          1.27  TOTAL NO. OF OBS.         ! LOOKS OK

KCMDDR1(NCD1TO )=  KNOOBS

!*          1.29  NO. OF AIREP OBS.

KCMDDR1(NCD1NAI)=  KNOAIRE

!*          1.30  NO. OF SATOB OBS.

KCMDDR1(NCD1NSA)=  KNOSATO

!*          1.31  NO. OF DRIBU OBS.

KCMDDR1(NCD1NDB)=  KNODRIB

!*          1.32  NO. OF TEMP OBS.

KCMDDR1(NCD1NTE)=  KNOTEMP

!*          1.33  NO. OF PILOT OBS.

KCMDDR1(NCD1NPI)=  KNOPILO

!*          1.34  NO. OF SATEM (NON-RADIANCE) OBS.

KCMDDR1(NCD1NSM)=  KNOSTNR

!*          1.35  NO. OF SATEM (RADIANCE) OBS.

KCMDDR1(NCD1NT )=  KNOSTRA

!*          1.36  NO. OF PAOB OBS.

KCMDDR1(NCD1NPA)=  KNOPAOB

!*          1.37  NO. OF SCATT. OBS.

KCMDDR1(NCD1SC )=  KNOSCAT

!*          1.38  NO. LIMB OBS.

KCMDDR1(NCD1NLM)=  KNOLIMB

!*          1.39  NO. OF SSMI/TRMM OBS.

KCMDDR1(NCD1NSSM)= KNOSSMI

!*          1.40  NO. OF LEVEL-1C/GEOS OBS.

KCMDDR1(NCD1NAT )= KNOSTRAA

!*          1.41  NO. OF RETRIEVED OZONE LAYERS OBS.

KCMDDR1(NCD1NRO3)= KNOREO3

!*          1.42  42-50 RESERVED ! NOT GOOD (=0)

DO JRES = 42 , 50
  KCMDDR1(JRES   )=  NMDI
ENDDO

!*          1.52  TYPE OF ANAL. (OI/VARIATIONAL/ETC.) ! to be looked at (set
!                  miss)

KCMDDR1(NCD1TVA)   =  NMDI
IF(LCANARI)     THEN
  KCMDDR1(NCD1TVA)=  1
ELSE
  IF(LSCREEN) THEN
    IF(L3DVAR) THEN
      KCMDDR1(NCD1TVA)=  3
    ELSE
      KCMDDR1(NCD1TVA)=  4
    ENDIF
  ENDIF
ENDIF

!*          1.53  IFS CONF. NO. ! to be looked at (set miss for now)

KCMDDR1(NCD1CON)=  NMDI

!*          1.54  IFS NO. OF TIME STEPS ! to be looked at (set miss for now)

KCMDDR1(NCD1NST)=  NMDI

!*          1.55  BASIC LEN. OF REP. HEADER ! to be looked at (set miss for
!                 now)

KCMDDR1(NCD1NC )=  NMDI

!*          1.56  BASIC LEN. OF REP. BODY ENTRY ! to be looked at (set miss)

KCMDDR1(NCD1BLB)=  NMDI

!*          1.57  NO. OF 1D VAR (TOVS) RETREIVED LEVELS ! not good (=0)

KCMDDR1(NCD11DL)=  43

!*          1.58  NO. OF 1D VAR (TOVS) UPPERAIR RETREIVED VARIABLES
!                 not good (=0)

KCMDDR1(NCD11DV)=  7

!*          1.59  NO. OF 1D VAR (TOVS) SINGLE LEVEL RETREIVED VARIABLES ! not
!                 good (=0)

KCMDDR1(NCD11DS)=  16

!*          1.60  MODEL PROFILES ! TO BE LOOKED at

KCMDDR1(NCD1MPF)=  0
IF(LMODPRF)              THEN
  KCMDDR1(NCD1MPF)    = IBSET(KCMDDR1(NCD1MPF), 0)
  IF(LMPSYNOP)             THEN
    KCMDDR1(NCD1MPF) = IBSET(KCMDDR1(NCD1MPF), 1)
  ENDIF
  IF(LMPAIREP)             THEN
    KCMDDR1(NCD1MPF) = IBSET(KCMDDR1(NCD1MPF), 2)
  ENDIF
  IF(LMPSATOB)             THEN
    KCMDDR1(NCD1MPF) = IBSET(KCMDDR1(NCD1MPF), 3)
  ENDIF
  IF(LMPDRIBU)             THEN
    KCMDDR1(NCD1MPF) = IBSET(KCMDDR1(NCD1MPF), 4)
  ENDIF
  IF(LMPTEMP )             THEN
    KCMDDR1(NCD1MPF) = IBSET(KCMDDR1(NCD1MPF), 5)
  ENDIF
  IF(LMPPILOT)             THEN
    KCMDDR1(NCD1MPF) = IBSET(KCMDDR1(NCD1MPF), 6)
  ENDIF
  IF(LMPSATEM)             THEN
    KCMDDR1(NCD1MPF) = IBSET(KCMDDR1(NCD1MPF), 7)
  ENDIF
  IF(LMPPAOB )             THEN
    KCMDDR1(NCD1MPF) = IBSET(KCMDDR1(NCD1MPF), 8)
  ENDIF
  IF(LMPSCAT )             THEN
    KCMDDR1(NCD1MPF) = IBSET(KCMDDR1(NCD1MPF), 9)
  ENDIF
  IF(LMPLIMB)             THEN
    KCMDDR1(NCD1MPF) = IBSET(KCMDDR1(NCD1MPF),10)
  ENDIF
ENDIF

!*          1.61  NO. OF MODEL SURFACE VARIABLES ! to be looked at (preset)

KCMDDR1(NCD1MSV)=  15

!*          1.62  NO. OF MODEL LEVELS ! to be looked at (preset)

KCMDDR1(NCD1MLV)=  31

!*          1.63  NO. OF MODEL UPPERAIR VARIABLES ! to be looked at (preset)

KCMDDR1(NCD1MUV)=   4

!*          1.75  NO. OF 1D VAR (SSMI/TRMM) RETREIVED LEVELS ! to be looked
!                 (preset)

KCMDDR1(NCD11DLS)=  40

!*          1.76  NO. OF 1D VAR (SSMI/TRMM) UPPERAIR RETREIVED ! to be looked 
!                 (preset)
!                 VARIABLES

KCMDDR1(NCD11DVS)=   7

!*          1.77  NO. OF 1D VAR (SSMI/TRMM) SINGLE LEVEL RETREIVED
!                 VARIABLES

KCMDDR1(NCD11DSS)=  15

!*          1.78  NO. OF 1D VAR (LEVEL-1C/GEOS) RETREIVED LEVELS

KCMDDR1(NCD11DLA)=  43

!*          1.79  NO. OF 1D VAR (LEVEL-1C/GEOS) UPPERAIR RETREIVED
!                 VARIABLES

KCMDDR1(NCD11DVA)=   7

!*          1.80  NO. OF 1D VAR (LEVEL-1C/GEOS) SINGLE LEVEL RETREIVED
!                 VARIABLES

KCMDDR1(NCD11DSA)=  16

!*          1.81  TOVS/LEVEL-1C/GEOS/SSMI/TRMM CMA OPTIONAL HEADER PART
!                 CONTENT : to be looked at

KCMDDR1(NCD1SOH)= 36731967

!*          1.82  82-100 SET TO MISSING

DO JRES = 82, 100
  KCMDDR1(JRES   )=  NMDI
ENDDO

!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------
 
WRITE (NULOUT,'('' ddr 1 out '')')
DO JPR = 1 , 1024
  WRITE (NULOUT,'('' '',i4,1x,i10)') JPR,KCMDDR1(JPR)
ENDDO

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('IFSODBDDR1F',1,ZHOOK_HANDLE)
END SUBROUTINE IFSODBDDR1F
