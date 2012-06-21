SUBROUTINE GRIDFPOS(LDCFU,LDPHYX,LDRQCFU,LDRQPHYX,KFLDCFU,KFLDPHY,KFLDXFU,&
 &LDLAG)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LFPART2  ,NSTOP    ,LARPEGEF ,LALLOPR
USE YOMDIM   , ONLY : NFPPHYB
USE YOMDPHY  , ONLY : NCSS
USE YOMFPC   , ONLY : WSXI     ,WDXI     ,WSXO     ,WDXO     ,&
           &WCXO     ,LTRACEFP
USE YOMPFPB  , ONLY : NLENPFPBL,GPFPBUF
USE YOMPHY   , ONLY : LMPHYS
USE PTRGP0   , ONLY : MSOILB0  ,MQLINU0  ,MWRENU0
USE YOMFPG   , ONLY : LFPOSHOR, LFPEZO
USE YOMFPEZO , ONLY : EZOBUF   ,NLENEPFPBL,GFPAUXBUF,NLENAUXFPBL
USE PTRFPB2  , ONLY : NFPVT0
USE YOMCT3   , ONLY : NSTEP

#ifdef DOC

!**** *GRIDFPOS*  - Full Post-Processing on grid point fields

!     PURPOSE.
!     --------
!        Performs horizontal post-processing on physical fields and
!        fluxes

!**   INTERFACE.
!     ----------
!       *CALL* *GRIDFPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!           LDCFU   : Post-processing on cumulated fluxes
!           LDPHYX  : Post-processing on physical fields or instantaneous fluxes
!           LDLAG   : Post-processing physics fields if called in lagged mode
!           LDRQCFU : cumulated fluxes activated
!           LDRQPHYX: Physics or instantaneous fluxes activated
!           KFLDCFU : Number of cumulated fluxes to be post-processed
!           KFLDPHY : Number of physical fields to be post-processed
!           KFLDXFU : Number of instantaneous fluxes to be post-processed

!        IMPLICIT ARGUMENTS
!        --------------------
!        NONE.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified : 95-07-24 by R. El Khatib (off-line reproductibility)
!        Modified : 95-10-30 by M.Hamrud (Changed CLCONF format)
!        Modified : 95-11-21 by R. El Khatib (buffers for off-line reproductibility)
!        Modified : 96-07-19 by R. El Khatib (clean up call to maxgpfv)
!        Modified : 96-08-06 by R. El Khatib (preprocessing of precipitation fields)
!        Modified : K. YESSAD (MARCH 1997): parallelisation of FULL-POS.
!        Modified : 97-08-15 by N. Wedi (LDLAG)
!        Modified : 98-01-28 by R. El Khatib (Modularity : PREGPFPOS)
!        Modified : 98-09-11 by R. El Khatib (modify fluxes only if LFPOSHOR)
!        Modified : 98-09-16 by G. Radnoti   ezone computations
!        Modified : 99-02-19 by R. El Khatib (EZOBUF allocated/released here) ; 
!                                             FPEZO2H called with CLIOCONF
!    R. El Khatib : 00-07-27 Compute and save aux. buffer anytime ; special conf 'G'
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KFLDCFU, KFLDPHY, KFLDXFU
LOGICAL,   INTENT(IN) :: LDCFU, LDLAG, LDPHYX, LDRQCFU, LDRQPHYX

CHARACTER*9 CLCONF
CHARACTER*1 CLIOCONF

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLVALC, LLVALD, LLVALS ! .T. if values have been provided in namelist.
LOGICAL :: LLCFU, LLXFU           ! To find which part of pp. should be activated
LOGICAL :: LLPHY, LLAUX           ! To find which part of pp. should be activated
LOGICAL :: LLBEFORE               ! =.T. before in-line post-processing
LOGICAL :: LLLXFU, LLLPHY         ! To save model data before post-processing

!-----------------------------------------------------------------------------

LLPHY=(KFLDPHY > 0).AND.LDPHYX
LLXFU=(KFLDXFU > 0).AND.LDRQPHYX.AND.LDPHYX
LLCFU=(KFLDCFU > 0).AND.LDRQCFU.AND.LDCFU
LLAUX=NFPVT0 > 0

! Auxilary buffer can contain physical surface fields or instantaneous fluxes : 
LLLPHY=LLPHY.OR.LLAUX
LLLXFU=LLXFU.OR.LLAUX

IF (LLPHY.OR.LLXFU.OR.LLCFU.OR.LLAUX) THEN


!*       1. SAVE MODEL GRID-POINT DATA AND PACK CURRENT DATA 
!           ------------------------------------------------

  IF (NSTOP > 0.AND..NOT.LFPART2) THEN
    LLBEFORE=.TRUE.
    CALL PREGPFPOS(LLBEFORE,LLLPHY,LLLXFU,LLCFU)
  ENDIF


!*       2. MODIFY PRECIPITATIONS FIELDS
!           ----------------------------

  IF (LFPOSHOR) THEN
    IF (LLCFU) THEN
      CALL FPMODCFU
    ENDIF
    IF (LLXFU) THEN
      CALL FPMODXFU
    ENDIF
  ENDIF


!*       3. COMPUTE MAX. VALUES RELATED TO SOIL MOISTURE
!           --------------------------------------------

!*       3.1 COMPUTE INPUT MAX. VALUES RELATED TO SOIL MOISTURE

  WSXI=_ONE_
  WDXI=_ONE_
  IF (LMPHYS) THEN
    CALL MAXGPFV(MWRENU0,WSXI)
    CALL MAXGPFV(MQLINU0,WDXI)
  ENDIF


!*       3.2 COMPUTE OUTPUT MAX. VALUES RELATED TO SOIL MOISTURE

  IF (WSXO == -999._JPRB) THEN
    LLVALS=.FALSE.
    WSXO=WSXI
  ELSE
    LLVALS=.TRUE.
  ENDIF
  IF (WDXO == -999._JPRB) THEN
    LLVALD=.FALSE.
    WDXO=WDXI
  ELSE
    LLVALD=.TRUE.
  ENDIF
  IF (WCXO == -999._JPRB) THEN
    LLVALC=.FALSE.
    WCXO=_ONE_
  ELSE
    LLVALC=.TRUE.
  ENDIF


!*       4. PERFORM POST-PROCESSING ON AUXILARY FIELDS
!           ------------------------------------------

  IF (LLAUX) THEN

!*       4.1 Allocate buffer

    IF (.NOT.ALLOCATED(GFPAUXBUF)) THEN
      ALLOCATE(GFPAUXBUF(NLENAUXFPBL))
      IF (LALLOPR) THEN
        WRITE(NULOUT,9990) 'GFPAUXBUF ',SIZE(GFPAUXBUF),SHAPE(GFPAUXBUF)
      ENDIF
    ENDIF

!*       4.2 Compute

    CLCONF(1:9)='0000G0000'
    WRITE(NULOUT,'('' NSTEP ='',I6,'' SCAN2H  '',A5)') NSTEP,CLCONF(3:7)
    CALL SCAN2H(CLCONF)

  ENDIF


!*       5. PERFORM POST-PROCESSING ON MAIN FIELDS
!           --------------------------------------

  IF (LLPHY.OR.LLXFU.OR.LLCFU) THEN

!*       5.1 Allocate buffers

    IF (NFPPHYB < KFLDPHY+KFLDXFU+KFLDCFU) THEN
      CALL ABOR1(' GRIDFPOS : OVERFLOW IS EXPECTED ON GPFPBUF !')
    ENDIF
    ALLOCATE(GPFPBUF(NLENPFPBL))
    IF (LALLOPR) THEN
      WRITE(NULOUT,9990) 'GPFPBUF  ',SIZE(GPFPBUF),SHAPE(GPFPBUF)
    ENDIF
    IF (LFPEZO) THEN
      ALLOCATE(EZOBUF(NLENEPFPBL))
      IF (LALLOPR) THEN
        WRITE(NULOUT,9990) 'EZOBUF    ',SIZE(EZOBUF),SHAPE(EZOBUF)
      ENDIF
    ENDIF
  
!*       5.2 Compute

    CLCONF(1:9)='0000P0000'
    WRITE(NULOUT,'('' NSTEP ='',I6,'' SCAN2H  '',A5)') NSTEP,CLCONF(3:7)
    CALL SCAN2H(CLCONF)
    CLIOCONF='I'
    IF (LFPEZO) THEN
      WRITE(NULOUT,'('' NSTEP ='',I6,'' FPEZO2H '',A1)') NSTEP,CLIOCONF
      CALL FPEZO2H(CLIOCONF)
    ENDIF

!*       5.3 Compute & write out to file

    IF (LARPEGEF) THEN
      CALL WRHFP(CLIOCONF)
    ELSE
      IF( LDLAG ) THEN
        CALL WRMLFPL(CLIOCONF)
      ELSE
        CALL WRMLFP(CLIOCONF)
      ENDIF
    ENDIF

!*       5.4 Release buffers

    DEALLOCATE(GPFPBUF)
    IF (LALLOPR) THEN
      WRITE(NULOUT,9991) 'GPFPBUF  '
    ENDIF
    IF (LFPEZO) THEN
      DEALLOCATE(EZOBUF)
      IF (LALLOPR) THEN
        WRITE(NULOUT,9991) 'EZOBUF   '
      ENDIF
    ENDIF

  ENDIF


!*       6. RESET MAX. VALUES RELATED TO SOIL MOISTURE
!           ------------------------------------------

  IF (.NOT.LLVALS) THEN
    WSXO=-999._JPRB
  ENDIF
  IF (.NOT.LLVALD) THEN
    WDXO=-999._JPRB
  ENDIF
  IF (.NOT.LLVALC) THEN
    WCXO=-999._JPRB
  ENDIF


!*       7. RECOVER MODEL GRID-POINT DATA
!           -----------------------------

  IF (NSTOP > 0.AND..NOT.LFPART2) THEN
    LLBEFORE=.FALSE.
    CALL PREGPFPOS(LLBEFORE,LLLPHY,LLLXFU,LLCFU)
  ENDIF

ENDIF

! ---------------------------------------------------------------------
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
9991 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')

RETURN
END SUBROUTINE GRIDFPOS
