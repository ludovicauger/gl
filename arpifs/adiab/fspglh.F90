SUBROUTINE FSPGLH(YDEPHY,YDRIP,YDDYN,KM,KMLOC,KSL,KDGL,KFLEVL,KFIELDS,PR1MU2,KMYLEVS,PFIELD,&
 & KPTRVOR,KPTRDIV,KPTRU,KPTRV,KPTRSC,KPTRNSD,KFLDUV,KFLDSC,KFLDNSD,&
 & KFLDPTRUV,KFLDPTRSC)  

!**** *FSPGLH* - Dynamics calculations in Fourier space

!     Purpose.
!     --------
!         Perform dynamics calculations in Fourier space, specifically in
!         Fourier space before transposition (where you have access to all
!         latitudes for a given zonal wave number M).

!**   Interface.
!     ----------
!        CALL FSPGLH(...)
!        Explicit arguments : 
!        -------------------- 
!        KM - zonal wavenumer
!        KMLOC - local zonal wavenumber
!!       KSL - first latitude for given KM
!        KDGL - number of Gaussian latitudes
!        KFIELDS - number of fields in PFIELD
!        PR1MU2 - gaussian grid geometry  1.-MU*MU  , cos(theta)**2
!        KMYLEVS - list of vertical levels handled by this processor/PE
!        PFIELD - fourier data
!        KPTRVOR - pointer to first vort.field in PFIELD
!        KPTRDIV - pointer to first div. field in PFIELD
!        KPTRU - pointer to first u field in PFIELD
!        KPTRV - pointer to first v field in PFIELD
!        KPTRSC  - pointer to first scalar field in PFIELD 
!        KPTRNSD  - pointer to first N.S der.  field in PFIELD
!        KFLDUV - number of u/v fields (also for vor. and div.)
!        KFLDSC - number of scalar fields
!        KFLDNSD - number of N.S der.  field
!        KFLDPTRUV - level list for U-V type fields
!        KFLDPTRSC - level list for scalar fields

!     Method.
!     -------
!       This routine is passed as an external to the transform package
!       when calling INV_TRANS. Inside the transform package the routine is 
!       invoked from routine FSPGL_INT. Tha argument list can thus not be
!       changed without a corrosponding change to this routine.
  
!     Externals.   None.
!     ----------
!     Author.
!     -------
!        Mats Hamrud *ECMWF*
!        Original : 00-10-26

!     Modifications.
!     --------------
!        P. Bechtold 26-Oct-2008  non-oro GWD (LEGWWMS)
!        G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TCSGLEG
!        K. Yessad (July 2014): Move some variables.
!        O. Marsden (Aug 2016): Pass R1MU2 and MYLEVS explicitly to routine as arguments
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMCT0   , ONLY : LSLAG
!!USE YOMDYNA  , ONLY : LRFRIC
USE YOMDYN   , ONLY : TDYN
USE YOEPHY   , ONLY : TEPHY
USE YOMRIP   , ONLY : TRIP

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDYN)        ,INTENT(IN)    :: YDDYN
TYPE(TEPHY)       ,INTENT(IN)    :: YDEPHY
TYPE(TRIP)        ,INTENT(IN)    :: YDRIP
INTEGER(KIND=JPIM),INTENT(IN)    :: KM 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEVL
REAL(KIND=JPRB)   ,INTENT(IN)    :: PR1MU2(KDGL)
INTEGER(KIND=JPIM),INTENT(IN)    :: KMYLEVS(KFLEVL)
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS 
REAL(KIND=JPRB)   ,TARGET,INTENT(INOUT) :: PFIELD(2*KFIELDS,0:KDGL+1) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPTRU 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDUV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDSC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDPTRUV(KFLDUV) 
INTEGER(KIND=JPIM)               :: KMLOC ! Argument NOT used
INTEGER(KIND=JPIM)               :: KPTRVOR ! Argument NOT used
INTEGER(KIND=JPIM)               :: KPTRDIV ! Argument NOT used 
INTEGER(KIND=JPIM)               :: KPTRV   ! Argument NOT used
INTEGER(KIND=JPIM)               :: KPTRSC  ! Argument NOT used
INTEGER(KIND=JPIM)               :: KPTRNSD ! Argument NOT used
INTEGER(KIND=JPIM)               :: KFLDNSD ! Argument NOT used
INTEGER(KIND=JPIM)               :: KFLDPTRSC(KFLDSC) ! Argument NOT used

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZCOS2
INTEGER(KIND=JPIM) :: JGL,JLEV,IR,ILEV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('FSPGLH',0,ZHOOK_HANDLE)
ASSOCIATE(RKRF=>YDDYN%RKRF, &
 & LEGWWMS=>YDEPHY%LEGWWMS, &
 & TSTEP=>YDRIP%TSTEP)
!     ------------------------------------------------------------------

!*       1.1.1  RAYLEIGH FRICTION ON U ( FOR M=0 ONLY)

IF (LEGWWMS) THEN
  IF(YDDYN%LRFRIC .AND. LSLAG) THEN
    IF(KM == 0) THEN
      DO JGL=KSL,KDGL-KSL+1
        ZCOS2 = PR1MU2(JGL)**6
        DO JLEV=1,KFLDUV
          IR = KPTRU+2*JLEV-2
          ILEV = KMYLEVS(KFLDPTRUV(JLEV))
  !       IF(PFIELD(IR,JGL) > 0.0_JPRB ) THEN
            PFIELD(IR,JGL) = PFIELD(IR,JGL)/(1.0_JPRB+RKRF(ILEV)*ZCOS2*TSTEP)
  !       ENDIF
        ENDDO
      ENDDO
    ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('FSPGLH',1,ZHOOK_HANDLE)
END SUBROUTINE FSPGLH
