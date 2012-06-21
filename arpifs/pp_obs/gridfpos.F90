SUBROUTINE GRIDFPOS (LDCFU,LDPHYX,LDRQCFU,LDRQPHYX,&
                     &KFLDCFU,KFLDPHY,KFLDXFU,LDLAG)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LFPART2  ,NSTOP    ,LARPEGEF ,LALLOPR
USE YOMDIM   , ONLY : NFPPHYB
USE YOMDPHY  , ONLY : NCSS
USE YOMFPC   , ONLY : WSXI     ,WDXI     ,WSXO     ,WDXO     ,&
            &WCXO     ,LTRACEFP
USE YOMPFPB  , ONLY : NLENPFPBL,GPFPBUF
USE YOEPHY   , ONLY : LEPHYS
USE YOMPHY   , ONLY : LMPHYS
USE PTRGP0   , ONLY : MSOILB0  ,MQLINU0  ,MWRENU0
USE YOMFPG   , ONLY : LFPOSHOR, LFPEZO
USE YOMFPEZO , ONLY : EZOBUF   ,NLENEPFPBL,GFPAUXBUF,NLENAUXFPBL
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
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLDCFU
INTEGER_M :: KFLDPHY
INTEGER_M :: KFLDXFU

!     DUMMY LOGICAL SCALARS
LOGICAL LDCFU
LOGICAL LDLAG
LOGICAL LDPHYX
LOGICAL LDRQCFU
LOGICAL LDRQPHYX



CHARACTER*9 CLCONF
CHARACTER*1 CLIOCONF

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLBEFORE, LLCFU, LLLPHY, LLPHY, LLVALC, LLVALD, LLVALS, LLXFU

!     LOCAL REAL SCALARS
REAL_B :: ZWCXI


LLPHY=(KFLDPHY > 0).AND.LDPHYX
LLXFU=(KFLDXFU > 0).AND.LDRQPHYX.AND.LDPHYX
LLCFU=(KFLDCFU > 0).AND.LDRQCFU.AND.LDCFU

IF (LLPHY.OR.LLXFU.OR.LLCFU) THEN


!*       1. SAVE MODEL GRID-POINT DATA AND PACK CURRENT DATA 
!           ------------------------------------------------

  IF (NSTOP > 0.AND..NOT.LFPART2) THEN
    LLLPHY=.TRUE.
    LLBEFORE=.TRUE.
    CALL PREGPFPOS(LLBEFORE,LLLPHY,LLXFU,LLCFU)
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


!*       3. PRINT OUT DIMENSIONS
!           --------------------

  IF (LTRACEFP) THEN
    WRITE(UNIT=NULOUT,FMT='('' GRIDFPOS PRINTS OUT '')')
    WRITE(UNIT=NULOUT,FMT='('' KFLDPHY = '',I4,'' KFLDCFU = '',&
     &I4,'' KFLDXFU = '',I4)') KFLDPHY,KFLDCFU,KFLDXFU
  ENDIF


!*       4. COMPUTE MAX. VALUES RELATED TO SOIL MOISTURE
!           --------------------------------------------

!*       4.1 COMPUTE INPUT MAX. VALUES RELATED TO SOIL MOISTURE

  IF (LMPHYS) THEN
    CALL MAXGPFV(MWRENU0,WSXI)
    CALL MAXGPFV(MQLINU0,WDXI)
  ELSE
!  not used ...
    WSXI=_ONE_
    WDXI=_ONE_
    ZWCXI=_ONE_
  ENDIF


!*       4.2 COMPUTE OUTPUT MAX. VALUES RELATED TO SOIL MOISTURE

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
  IF (LEPHYS.AND.WCXO == -999._JPRB) THEN
    LLVALC=.FALSE.
    WCXO=ZWCXI
  ELSE
    LLVALC=.TRUE.
  ENDIF


!*       5. ALLOCATE BUFFER
!           ---------------

  IF (NFPPHYB < KFLDPHY+KFLDXFU+KFLDCFU) THEN
    CALL ABOR1(' GRIDFPOS : OVERFLOW IS EXPECTED ON GPFPBUF !')
  ELSE
    ALLOCATE(GPFPBUF(NLENPFPBL))
    IF (LALLOPR) THEN
      WRITE(NULOUT,9990) 'GPFPBUF  ',SIZE(GPFPBUF),SHAPE(GPFPBUF)
    ENDIF
    IF (LFPEZO) THEN
      ALLOCATE(EZOBUF(NLENEPFPBL))
      ALLOCATE(GFPAUXBUF(NLENAUXFPBL))
      IF (LALLOPR) THEN
        WRITE(NULOUT,9990) 'EZOBUF    ',SIZE(EZOBUF),SHAPE(EZOBUF)
        WRITE(NULOUT,9990) 'GFPAUXBUF ',SIZE(GFPAUXBUF),SHAPE(GFPAUXBUF)
      ENDIF
    ENDIF
  ENDIF

!*       6. PERFORM POST-PROCESSING
!           -----------------------

  CLCONF(1:9)='0000P0000'
  CALL SCAN2H(CLCONF)
  CLIOCONF='I'
  IF (LFPEZO) THEN
    CALL FPEZO2H(CLIOCONF)
  ENDIF
  IF(LARPEGEF) THEN
    CALL WRHFP(CLIOCONF)
  ELSE
    IF( LDLAG ) THEN
      CALL WRMLFPL(CLIOCONF)
    ELSE
      CALL WRMLFP(CLIOCONF)
    ENDIF
  ENDIF


!*       7. RELEASE BUFFER
!           --------------

  DEALLOCATE(GPFPBUF)
  IF (LALLOPR) THEN
    WRITE(NULOUT,9991) 'GPFPBUF  '
  ENDIF
  IF (LFPEZO) THEN
    DEALLOCATE(GFPAUXBUF)
    DEALLOCATE(EZOBUF)
    IF (LALLOPR) THEN
      WRITE(NULOUT,9991) 'EZOBUF   '
      WRITE(NULOUT,9991) 'GFPAUXBUF'
    ENDIF
  ENDIF


!*       8. RESET MAX. VALUES RELATED TO SOIL MOISTURE
!           ------------------------------------------

  IF (.NOT.LLVALS) THEN
    WSXO=-999._JPRB
  ENDIF
  IF (.NOT.LLVALD) THEN
    WDXO=-999._JPRB
  ENDIF
  IF (LEPHYS) THEN
    IF (.NOT.LLVALC) THEN
      WCXO=-999._JPRB
    ENDIF
  ENDIF


!*       9. RECOVER MODEL GRID-POINT DATA
!           -----------------------------

  IF (NSTOP > 0.AND..NOT.LFPART2) THEN
    LLLPHY=.TRUE.
    LLBEFORE=.FALSE.
    CALL PREGPFPOS(LLBEFORE,LLLPHY,LLXFU,LLCFU)
  ENDIF

ENDIF
! ---------------------------------------------------------------------
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
9991 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')

RETURN
END SUBROUTINE GRIDFPOS
