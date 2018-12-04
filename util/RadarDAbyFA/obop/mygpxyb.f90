SUBROUTINE MYGPXYB(KFLEV,PVDELB,PVC,&
 & PRES,PDELP,PRDELP,PLNPR,PALPH,PRTGR,&
 & PRPRES,PRPP)  

!**** *GPXYB* - Computes auxillary arrays

!     Purpose.
!     --------
!           COMPUTES AUXILLARY ARRAYS RELATED TO THE HYBRID COORDINATE

!     ------------------------------------------------------------------

use mod_kons, only: jpim, jprb, RD, RCVD, NDLNPR, TOPPRES, RHYDR0

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=jpim),INTENT(IN)    :: KFLEV 
REAL(KIND=jprb)   ,INTENT(IN)    :: PVDELB(KFLEV) 
REAL(KIND=jprb)   ,INTENT(IN)    :: PVC(KFLEV) 
REAL(KIND=jprb)   ,INTENT(IN)    :: PRES(0:KFLEV) 
REAL(KIND=jprb)   ,INTENT(INOUT) :: PDELP(KFLEV) 
REAL(KIND=jprb)   ,INTENT(INOUT) :: PRDELP(KFLEV) 
REAL(KIND=jprb)   ,INTENT(INOUT) :: PLNPR(KFLEV) 
REAL(KIND=jprb)   ,INTENT(OUT)   :: PALPH(KFLEV) 
REAL(KIND=jprb)   ,INTENT(OUT)   :: PRTGR(KFLEV) 
REAL(KIND=jprb)   ,INTENT(OUT)   :: PRPRES(KFLEV) 
REAL(KIND=jprb)   ,INTENT(INOUT) :: PRPP(KFLEV) 

!     ------------------------------------------------------------------

INTEGER(KIND=jpim) :: IFIRST, JLEV, JLON, JJ, JTEMP, JM

REAL(KIND=jprb) :: ZRPRES(2)

!     ------------------------------------------------------------------

!*       0.    Level to begin normal computations
!              ----------------------------------

! This is introduced to allow the use of GPXYB without the implicit
! assumption that the top level input for pressure is 0 hPa. This
! is used in the surface observation operators where you do not want
! to compute geopotential at all model levels.
! The first block if is for economy (no do loop start up) and the second
! for safety.

IF(PRES(0) <= TOPPRES)THEN
  IFIRST=2
ELSE
  IFIRST=1
    IF(PRES(0) <= TOPPRES)then
      IFIRST=2
    ENDIF
ENDIF
!     ------------------------------------------------------------------

!*       1.    COMPUTES EVERYTHING.
!              --------------------

! this is NOT option by default

IF(NDLNPR == 0) THEN

  JJ=1
  JM=2
    if ( abs(PRES(IFIRST-1)) < epsilon(TOPPRES) ) Then
    write(*,*) 'IFIRST ',IFIRST,' PRES ',PRES(IFIRST-1)
    stop
    endif
 
    ZRPRES(JM)=1.0_jprb/PRES(IFIRST-1)
  DO JLEV=IFIRST,KFLEV

    if ( abs(PRES(JLEV)) < epsilon(TOPPRES) ) Then
    write(*,*) 'JLEV ',JLEV,' PRES ',PRES(JLEV)
    stop
    endif

      ZRPRES(JJ)=1.0_jprb/PRES(JLEV)
      PDELP (JLEV)=PRES(JLEV)-PRES(JLEV-1)

    if ( abs(PDELP(JLEV)) < epsilon(TOPPRES) ) Then
    write(*,*) 'JLEV ',JLEV,' PDELP ',PRES(JLEV)
    stop
    endif

      PRDELP(JLEV)=1.0_jprb/PDELP(JLEV)

      PLNPR (JLEV)=LOG(PRES(JLEV)*ZRPRES(JM))
      PRPRES(JLEV)=ZRPRES(JJ)
      PALPH (JLEV)=1.0_jprb-PRES(JLEV-1)*PRDELP(JLEV)&
       & *PLNPR(JLEV)  
      PRPP  (JLEV)=ZRPRES(JJ)*ZRPRES(JM)
      PRTGR (JLEV)=PRDELP(JLEV)&
       & *(PVDELB(JLEV)+PVC(JLEV)*PLNPR(JLEV)*PRDELP(JLEV))
    JTEMP=JM
    JM=JJ
    JJ=JTEMP
  ENDDO

  DO JLEV=1,IFIRST-1
      PDELP (JLEV)=PRES(JLEV)-PRES(JLEV-1)

    if ( abs(PDELP(JLEV)) < epsilon(TOPPRES) ) Then
    write(*,*) 'JLEV ',JLEV,' PDELP (2) ',PRES(JLEV)
    stop
    endif

      PRDELP(JLEV)=1.0_jprb/PDELP(JLEV)
      PLNPR (JLEV)=LOG(PRES(1)/TOPPRES)

    if ( abs(PRES(1)) < epsilon(TOPPRES) ) Then
    write(*,*) 'JLEV  1 PRES(1); ',PRES(1)
    stop
    endif

      PRPRES(JLEV)=1.0_jprb/PRES(1)
      PALPH (JLEV)=RHYDR0

    if ( abs(PRES(1)*TOPPRES) < epsilon(TOPPRES) ) Then
    write(*,*) 'PRES(1)*TOPPRES ',PRES(1)*TOPPRES
    stop
    endif


      PRPP  (JLEV)=1.0_jprb/(PRES(1)*TOPPRES)
      PRTGR (JLEV)=PRDELP(JLEV)*PVDELB(JLEV)
  ENDDO

ELSEIF(NDLNPR == 1) THEN

  DO JLEV=IFIRST,KFLEV
      PDELP (JLEV)=PRES(JLEV)-PRES(JLEV-1)
      PRDELP(JLEV)=1.0_jprb/PDELP(JLEV)
      PRPP  (JLEV)=1.0_jprb/(PRES(JLEV)*PRES(JLEV-1))
      PLNPR (JLEV)=PDELP(JLEV)*SQRT(PRPP(JLEV))
      PALPH (JLEV)=1.0_jprb-PRES(JLEV-1)*PRDELP(JLEV)*PLNPR(JLEV)
      PRTGR (JLEV)=PRDELP(JLEV)&
       & *(PVDELB(JLEV)+PVC(JLEV)*PLNPR(JLEV)*PRDELP(JLEV))
      PRPRES(JLEV)=1.0_jprb/PRES(JLEV)
  ENDDO

  DO JLEV=1,IFIRST-1
      PDELP (JLEV)=PRES(JLEV)
      PRDELP(JLEV)=1.0_jprb/PDELP(JLEV)
      PLNPR (JLEV)=2.0_jprb+RCVD/RD
      PALPH (JLEV)=1.0_jprb
      PRTGR (JLEV)=PRDELP(JLEV)*PVDELB(JLEV)
      PRPRES(JLEV)=1.0_jprb/PRES(1)
      PRPP  (JLEV)=(PLNPR(JLEV)*PRDELP(JLEV))**2
  ENDDO

ENDIF


!     ------------------------------------------------------------------

END SUBROUTINE MYGPXYB
