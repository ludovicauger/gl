      SUBROUTINE SUECRAD (KULOUT, KLEV, PETAH )


!**** *SUECRAD*   - INITIALIZE COMMONS YOERxx CONTROLLING RADIATION

!     PURPOSE.
!     --------
!           INITIALIZE YOERAD, THE COMMON THAT CONTROLS THE
!           RADIATION OF THE MODEL, AND YOERDU THAT INCLUDES
!           ADJUSTABLE PARAMETERS FOR RADIATION COMPUTATIONS

!**   INTERFACE.
!     ----------
!        CALL *SUECRAD* FROM *SUPHEC*
!              -------        ------

!        EXPLICIT ARGUMENTS :
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        COMMONS YOERAD, YOERDU

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        SUAER, SUAERH, SUAERV, SULW, SUSW, SUOCST, SUSAT

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 88-12-15
!        P.COURTIER AND M.HAMRUD NAME SURAD ALREADY USED
!        Modified 93-11-15 by Ph. Dandin : FMR scheme with MF
!        Modified 95-12 by PhD : Cloud overlapping hypothesis for FMR
!        980317 JJMorcrette clean-up (NRAD, NFLUX)
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : LMESSP   ,LOUTPUT
      USE YOMDIM   , ONLY : NDLON    ,NSMAX    ,LGPO3
      USE YOMDYN   , ONLY : TSTEP
      USE YOMLUN   , ONLY : NULNAM
      USE YOMCST   , ONLY : RDAY     ,RG       ,RCPD
      USE YOMCFU   , ONLY : NFRRC
      USE YOMPHY   , ONLY : LRAYFM
      USE YOEPHY   , ONLY : LEPHYS   ,LERADI
      USE YOERAD   , ONLY : NAER     ,NMODE    ,NOZOCL   ,
     &            NRADFR   ,NRADPFR  ,NRADPLA  ,NRINT    ,
     &            NRADNFR  ,NRADSFR  ,NOVLP    ,NRPROMA  ,NRADF2C  ,
     &            NRADC2F  ,NLW      ,NSW      ,NTSW     ,NCSRADF  ,
     &            LERAD6H  ,LERADHS  ,LEPO3RA  ,LRADLB   ,LONEWSW  ,
     &            LOWCYF   ,LOWCAS   ,LOIEBCU  ,LOISUSH  ,LOIOULI  ,
     &            LECSRAD
      USE YOERDU   , ONLY : NUAER    ,NTRAER   ,RCDAY    ,R10E     ,
     &            REPLOG   ,REPSC    ,REPSCO   ,REPSCQ   ,REPSCT   ,
     &            REPSCW   ,DIFF
      USE YOEAERD  , ONLY : CVDAES   ,CVDAEL   ,CVDAEU   ,CVDAED   ,
     &            RCAEOPS  ,RCAEOPL  ,RCAEOPU  ,RCAEOPD  ,RCTRBGA  ,
     &            RCVOBGA  ,RCSTBGA  ,RCTRPT   ,RCAEADM  ,RCAEROS  ,
     &            RCAEADK
      USE YOMPRAD  , ONLY : LODBGRADI,LODBGRADL

      IMPLICIT LOGICAL (L)
#include "naerad.h"
!      ----------------------------------------------------------------

      REAL PETAH(KLEV+1)

!      ----------------------------------------------------------------

!*         1.       SET DEFAULT VALUES.
!                   -------------------


!*         1.1      PRESET INDICES IN *YOERAD*
!                   --------------------------


      LERAD6H=.TRUE.
      LERADHS=.TRUE.
      LONEWSW=.TRUE.
      LOWCYF =.TRUE.
      LOWCAS =.FALSE.
      LOIEBCU=.TRUE.
      LOISUSH=.FALSE.
      LOIOULI=.FALSE.
      LECSRAD=.FALSE.

      LEPO3RA=.FALSE.
      LRADLB=.TRUE.
      NAER   =1
      NMODE  =0
      NOZOCL =1
      NRADFR =-3
      NRADPFR=0
      NRADPLA=15
      NRINT  =4
      NRADF2C=2
      NRADC2F=2
!      NUAER  = 31
!      NTRAER = 19
      NUAER  = 24
      NTRAER = 15
      NOVLP = 1
      NLW    = 6
      NTSW   = 4
      NSW    = 2
      NCSRADF= 1
      IF(NSMAX.GE.106) THEN
        NRPROMA = 80
      ELSEIF(NSMAX.EQ.63) THEN
        NRPROMA=48
      ELSE    
        NRPROMA=64
      ENDIF  

!*         1.2      PRESET SWITCHES IN *YOESAT*
!                   ---------------------------


      IGEO=0
      LLGEOSE =.FALSE.
      LLGEOSW =.FALSE.
      LLGMS   =.FALSE.
      LLINDSA =.FALSE.
      LLMTO   =.FALSE.

!*         1.3      SET SECURITY PARAMETERS
!                   -----------------------


      REPSC  = 1.E-12
      REPSCO = 1.E-12
      REPSCQ = 1.E-12
      REPSCT = 1.E-12
      REPSCW = 1.E-12
      REPLOG = 1.E-12

!     ------------------------------------------------------------------

!*         2.       READ VALUES OF RADIATION CONFIGURATION
!                   --------------------------------------


      CALL POSNAM(NULNAM,'NAERAD')
      READ (NULNAM,NAERAD)

!     INITIALISE DATA STRUCTURES REQUIRED FOR RADIATION INTERPOLATION

      LODBGRADI=.FALSE.
      CALL SUECRADI

      IF( LMESSP )THEN

!     INITIALISE DATA STRUCTURES REQUIRED FOR RADIATION COURSE GRID
!     LOAD BALANCING

        LODBGRADL=.FALSE.
        CALL SUECRADL
      ENDIF

!      ----------------------------------------------------------------

!*       3.    INITIALIZE RADIATION COEFFICIENTS.
!              ----------------------------------


      RCDAY   = RDAY * RG / RCPD
      DIFF   = 1.66
      R10E   = 0.4342945

      CALL SURDI

!      ----------------------------------------------------------------

!*       4.    INITIALIZE RADIATION ABSORPTION COEFFICIENTS
!              --------------------------------------------


      CALL SULWN
      CALL SUSWN   (NTSW,NSW)
      CALL SUCLOPN (NTSW,NSW)
      WRITE(UNIT=KULOUT,FMT='('' NLW,NSW SET EQUAL TO:'',2I3)') NLW,NSW
      IF (.NOT.LONEWSW .OR. ((NSW.NE.2).AND.(NSW.NE.4)) ) THEN
        WRITE(UNIT=KULOUT,FMT='(''Wrong SW Configuration'',L8,I3)')
     &   LONEWSW,NSW 
      ENDIF       

!      ----------------------------------------------------------------

!*       5.    INITIALIZE AEROSOL OPTICAL PARAMETERS AND DISTRIBUTION
!              ------------------------------------------------------


!- optical properties
!      CALL SUAERL
!      CALL SUAERSN (NTSW,NSW)

!- horizontal distribution      
      CALL SUAERH

!- vertical distribution
      CALL SUAERV ( KLEV  , PETAH
     &  , CVDAES , CVDAEL , CVDAEU , CVDAED
     &  , RCTRBGA, RCVOBGA, RCSTBGA, RCAEOPS, RCAEOPL, RCAEOPU
     &  , RCAEOPD, RCTRPT , RCAEADK, RCAEADM, RCAEROS
     &  )

!      ----------------------------------------------------------------

!*       6.    INITIALIZE SATELLITE GEOMETRICAL/RADIOMETRIC PARAMETERS
!              -------------------------------------------------------


      IF (LEPHYS .AND. NMODE.GT.1) THEN
        CALL SUSAT
      ENDIF

!      ----------------------------------------------------------------

!*       7.    INITIALIZE CLIMATOLOGICAL OZONE DISTRIBUTION
!              --------------------------------------------
!                  (not done here!!!  called from APLPAR as it depends
!                     on model pressure levels!)

!      ----------------------------------------------------------------

!*       8.    SET UP MODEL CONFIGURATION FOR TIME-SPACE INTERPOLATION
!              -------------------------------------------------------


      ZTSTEP=MAX(TSTEP,1.0)
      ZSTPHR=3600./ZTSTEP
      IRADFR=NRADFR
      IF(NRADFR.LT.0) THEN
        NRADFR=-NRADFR*ZSTPHR+0.5
      ENDIF
      NRADPFR=NRADPFR*NRADFR
      IF (MOD(NRADPLA,2).EQ.0 .AND. NRADPLA.NE.0) THEN
        NRADPLA=NRADPLA+1
      ENDIF

      IST1HR=ZSTPHR+0.05
      IST6HR=6.*ZSTPHR+0.05
      IF (MOD(3600.,ZTSTEP).GT.0.1) THEN
 801    CONTINUE
        IST1HR=IST1HR+1
        IF (MOD(IST6HR,IST1HR).NE.0) GO TO 801
      ENDIF
      NRADSFR=IST1HR
      NRADNFR=NRADFR

      IF(LRAYFM) THEN
        NRPROMA=NDLON+6+(1-MOD(NDLON,2))
      ENDIF

      IF(NFRRC.NE.0) THEN
        NFRRC=NRADFR
      ENDIF


!      ----------------------------------------------------------------

!*       9.    PRINT FINAL VALUES.
!              -------------------

      IF (LOUTPUT) THEN
        WRITE(UNIT=KULOUT,FMT='('' COMMON YOERAD '')')
        WRITE(UNIT=KULOUT,FMT='('' LERADI  = '',L5
     &   ,'' LERAD6H = '',L5)')
     &   LERADI,LERAD6H
        WRITE(UNIT=KULOUT,FMT='('' LEPO3RA  = '',L5)')
     &   LEPO3RA
        IF(LEPO3RA.AND..NOT.LGPO3) THEN
          WRITE(UNIT=KULOUT,
     &     FMT='('' PROGNOSTIC OZONE PASSED TO RADIATION'',
     &     ''(LEPO3RA=.T.) BUT LGPO3=.F.!, CALL ABORT'')')
          CALL ABOR1(' ABOR1 CALLED SUECRAD')
        ENDIF
        WRITE(UNIT=KULOUT,FMT='('' NRADFR  = '',I2
     &   ,'' NRADPFR = '',I3
     &   ,'' NRADPLA = '',I2
     &   ,'' NRINT   = '',I1
     &   ,'' NRPROMA = '',I5
     &   ,'' NRADF2C = '',I1
     &   ,'' NRADC2F = '',I1
     &   )')
     &   NRADFR,NRADPFR,NRADPLA,NRINT,
     &   NRPROMA,NRADF2C,NRADC2F
        WRITE(UNIT=KULOUT,FMT='('' LERADHS= '',L5
     &   ,'' NMODE = '',I1
     &   ,'' NOZOCL= '',I1
     &   ,'' NAER  = '',I1
     &   )')
     &   LERADHS,NMODE,NOZOCL,NAER
        WRITE(UNIT=KULOUT,FMT='('' LONEWSW= '',L5
     &   ,'' LOWCYF = '',L5
     &   ,'' LOWCAS = '',L5
     &   ,'' LOIEBCU= '',L5
     &   ,'' LOISUSH= '',L5
     &   ,'' LOIOULI= '',L5
     &   )')
     &   LONEWSW,LOWCYF,LOWCAS,LOIEBCU,LOISUSH,LOIOULI
        WRITE(UNIT=KULOUT,FMT='('' WARNING! NFRRC SET EQUAL TO NRADFR:''
     &   ,'' NFRRC   = '',I2
     &   )')
     &   NFRRC
        WRITE(UNIT=KULOUT,FMT='('' WARNING! CLOUD OVERLAP ASSUMPT. IS''
     &   ,'' NOVLP   = '',I2
     &   )')
     &   NOVLP
        WRITE(UNIT=KULOUT,FMT='('' IGEO  = '',I1
     &   ,'' LLGEOSE = '',L5
     &   ,'' LLGEOSW = '',L5
     &   ,'' LLGMS   = '',L5
     &   ,'' LLINDSA = '',L5
     &   ,'' LLMTO   = '',L5
     &   )')
     &   IGEO,LLGEOSE,LLGEOSW,LLGMS,LLINDSA,LLMTO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUECRAD
