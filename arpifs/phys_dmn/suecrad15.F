      SUBROUTINE SUECRAD15 (KULOUT, KLEV, PETAH )


!**** *SUECRAD15*   - INITIALIZE COMMONS YOMRxx15 CONTROLLING RADIATION
!****                 FROZEN VERSION (CYCLE 15) OF SUECRAD

!     PURPOSE.
!     --------
!           INITIALIZE YOMRAD15, THE COMMON THAT CONTROLS THE
!           RADIATION OF THE MODEL, AND YOMRDU15 THAT INCLUDES
!           ADJUSTABLE PARAMETERS FOR RADIATION COMPUTATIONS

!**   INTERFACE.
!     ----------
!        CALL *SUECRAD15* FROM *SUPHEC*
!              ---------        ------

!        EXPLICIT ARGUMENTS :
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        COMMONS YOMRAD15, YOMRDU15

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        SUAER, SUAERH, SUAERV, SULW, SUSW, SUCLD, SUOCST, SUSAT

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        96-11: Ph. Dandin. Meteo-France
!        ORIGINAL : 88-12-15 BY JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------

!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : LOUTPUT
      USE YOMDIM   , ONLY : NDLON    ,NSMAX
      USE YOMDYN   , ONLY : TSTEP
      USE YOMLUN   , ONLY : NULNAM
      USE YOMCST   , ONLY : RDAY     ,RG       ,R        ,RCPD
      USE YOMCFU   , ONLY : NFRRC
      USE YOMPHY   , ONLY : LRAYFM15
      USE YOEPHY   , ONLY : LEPHYS   ,LERADI
      USE YOMRAD15 , ONLY : NAER15   ,NFLUX15  ,NMODE15  ,NRAD15   ,
     &            NRADFR15 ,NRADPFR15,NRADPLA15,NRINT15  ,NRADNFR15,
     &            NRADSFR15,NOVLP15  ,NRPROMA15,NRADF2C15,NRADC2F15,
     &            LERAD6H15,LERADHS15
      USE YOERAD   , ONLY : NAER
      USE YOMRDU15 , ONLY : NUAER15  ,NTRAER15 ,RCDAY15  ,R10E15   ,
     &            REELOG15 ,REPSC15  ,REPSCO15 ,REPSCQ15 ,REPSCT15 ,
     &            REPSCW15 ,DIFF15
      USE YOMAERD15, ONLY : CVDAES15 ,CVDAEL15 ,CVDAEU15 ,CVDAED15 ,
     &            RCAEOPS15,RCAEOPL15,RCAEOPU15,RCAEOPD15,RCTRBGA15,
     &            RCVOBGA15,RCSTBGA15,RCTRPT15 ,RCAEADM15,RCAEROS15,
     &            RCAEADK15
      USE YOMPRAD  , ONLY : LODBGRADI,LODBGRADL
      USE YOMAER15 , ONLY : TAUA15   ,RPIZA15  ,RCGA15   ,RAER15

      IMPLICIT LOGICAL (L)
#include "namrad15.h"
!      ----------------------------------------------------------------

      REAL PETAH(KLEV+1)
      LOGICAL LLMESS

!      ----------------------------------------------------------------

!*         1.       SET DEFAULT VALUES.
!                   -------------------


!*         1.1      PRESET INDICES IN *YOMRAD15*
!                   --------------------------


      LLMESS=.FALSE.
      LERAD6H15=.TRUE.
      LERADHS15=.TRUE.
      NAER15   =1
      NAER=0
      NFLUX15  =6
      NMODE15  =0
      NRAD15   =1
      NRADFR15 =-3
      NRADPFR15=36
      NRADPLA15=15
      NRINT15  =4
      NRADF2C15=1
      NRADC2F15=1
      NUAER15  = 24
      NTRAER15 = 15
      NOVLP15 = 1
      IF(NSMAX.GE.106) THEN
        NRPROMA15 = 80
      ELSEIF(NSMAX.EQ.63) THEN
        NRPROMA15=48
      ELSE    
        NRPROMA15=20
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


      REPSC15  = 1.E-12
      REPSCO15 = 1.E-12
      REPSCQ15 = 1.E-12
      REPSCT15 = 1.E-12
      REPSCW15 = 1.E-12
      REELOG15 = 1.E-12

!     ------------------------------------------------------------------

!*         2.       READ VALUES OF RADIATION CONFIGURATION
!                   --------------------------------------


      CALL POSNAM(NULNAM,'NAMRAD15')
      READ (NULNAM,NAMRAD15)

!     INITIALISE DATA STRUCTURES REQUIRED FOR RADIATION INTERPOLATION

      LODBGRADI=.FALSE.
      CALL SUECRADI15

      IF( LLMESS )THEN

!     INITIALISE DATA STRUCTURES REQUIRED FOR RADIATION COURSE GRID
!     LOAD BALANCING

        LODBGRADL=.FALSE.
        CALL SUECRADL
      ENDIF

!      ----------------------------------------------------------------

!*       3.    INITIALIZE RADIATION COEFFICIENTS.
!              ----------------------------------


      RCDAY15  = RDAY * RG / RCPD
      DIFF15   = 1.66
      R10E15   = 0.4342945

      CALL SURDI15

!      ----------------------------------------------------------------

!*       4.    INITIALIZE RADIATION ABSORPTION COEFFICIENTS
!              --------------------------------------------


      CALL SULW15
      CALL SUSW15

!      ----------------------------------------------------------------

!*       5.    INITIALIZE AEROSOL OPTICAL PARAMETERS AND DISTRIBUTION
!              ------------------------------------------------------


!     INITIALIZATION DONE IN BLOCK DATA SUAERHBD

!     CALL SUAERH

      CALL SUAERV15 ( KLEV  , PETAH
     &, CVDAES15, CVDAEL15, CVDAEU15, CVDAED15
     &, RCTRBGA15, RCVOBGA15, RCSTBGA15, RCAEOPS15, RCAEOPL15, RCAEOPU15
     &, RCAEOPD15, RCTRPT15 , RCAEADK15, RCAEADM15, RCAEROS15        )

!      ----------------------------------------------------------------

!*       6.    INITIALIZE SATELLITE GEOMETRICAL/RADIOMETRIC PARAMETERS
!              -------------------------------------------------------


      IF (LEPHYS) THEN
        IF (NMODE15.GT.1) THEN
          CALL SUSAT
        ENDIF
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
      IRADFR=NRADFR15
      IF(NRADFR15.LT.0) THEN
        NRADFR15=-NRADFR15*ZSTPHR+0.5
      ENDIF
      NRADPFR15=NRADPFR15*NRADFR15
      IF (MOD(NRADPLA15,2).EQ.0 .AND. NRADPLA15.NE.0) THEN
        NRADPLA15=NRADPLA15+1
      ENDIF

      IST1HR=ZSTPHR+0.05
      IST6HR=6.*ZSTPHR+0.05
      IF (MOD(3600.,ZTSTEP).GT.0.1) THEN
 801    CONTINUE
        IST1HR=IST1HR+1
        IF (MOD(IST6HR,IST1HR).NE.0) GO TO 801
      ENDIF
      NRADSFR15=IST1HR
      NRADNFR15=NRADFR15

      IF(LRAYFM15) THEN
        NRPROMA15=NDLON+6+(1-MOD(NDLON,2))
      ENDIF

      IF(NFRRC.NE.0) THEN
        NFRRC=NRADFR15
      ENDIF


!      ----------------------------------------------------------------

!*       9.    PRINT FINAL VALUES.
!              -------------------

      IF (LOUTPUT) THEN
        WRITE(UNIT=KULOUT,FMT='('' COMMON YOMRAD15 '')')
        WRITE(UNIT=KULOUT,FMT='('' LERADI  = '',L5
     &   ,'' LERAD6H15 = '',L5)')
     &   LERADI,LERAD6H15
        WRITE(UNIT=KULOUT,FMT='('' NRADFR15  = '',I2
     &   ,'' NRADPFR15 = '',I3
     &   ,'' NRADPLA15 = '',I2
     &   ,'' NRINT15   = '',I1
     &   ,'' NRPROMA15 = '',I5
     &   ,'' NRADF2C15 = '',I1
     &   ,'' NRADC2F15 = '',I1
     &   )')
     &   NRADFR15,NRADPFR15,NRADPLA15,NRINT15,
     &   NRPROMA15,NRADF2C15,NRADC2F15
        WRITE(UNIT=KULOUT,FMT='('' LERADHS15= '',L5
     &   ,'' NMODE15 = '',I1
     &   ,'' NAER15  = '',I1
     &   ,'' NFLUX15 = '',I2
     &   ,'' NRAD15  = '',I2
     &   )')
     &   LERADHS15,NMODE15,NAER15,NFLUX15,NRAD15
        WRITE(KULOUT,FMT='('' WARNING! NFRRC SET EQUAL TO NRADFR15:''
     &   ,'' NFRRC   = '',I2
     &   )')
     &   NFRRC
        WRITE(KULOUT,FMT='('' WARNING! CLOUD OVERLAP ASSUMPTION IS''
     &   ,'' NOVLP15   = '',I2
     &   )')
     &   NOVLP15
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
      END SUBROUTINE SUECRAD15
