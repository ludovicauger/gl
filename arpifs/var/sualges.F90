SUBROUTINE SUALGES

!      SUALGES - Allocate arrays used in computation of first guess constraint.

!     Purpose: Allocate background-related arrays for Jb and for Canari OI.
!     -------

!     Interface: called from SU0YOMB
!     ---------

!     Author: BILL HECKLEY 90-07-04
!     ------

!     Modifications:
!     -------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      M.Fisher      17-Mar-2004 Wavelet Jb
!      M.Fisher      15-Feb-2013 CVA_DATA
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPRB, JPIM
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMGEM   , ONLY : YRGEM
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NCONF, LCANARI, LSIMOB, LSPBSBAL
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMJG    , ONLY : JB_STRUCT
USE QASSET   , ONLY : ESIG
USE YOMGRIB  , ONLY : NGRBLNSP, NGRBT, NGRBO3
USE YOMCVA   , ONLY : CVA_DATA
USE GRIDPOINT_BUFFERS_MIX , ONLY : ALLOCATE_GRIDPOINT_BUFFER

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: JFIELD
!     ------------------------------------------------------------------
!     1. Allocate arrays for variational background constraint Jb
!        --------------------------------------------------------

ASSOCIATE(NGPTOT=>YRGEM%NGPTOT, &
 & NSPEC2=>YRDIM%NSPEC2, NSMAX=>YRDIM%NSMAX, NCMAX=>YRDIM%NCMAX, &
 & NFLEVG=>YRDIMV%NFLEVG)
IF (LHOOK) CALL DR_HOOK('SUALGES',0,ZHOOK_HANDLE)

IF( (ABS(NCONF)/100 == 1.AND..NOT.LSIMOB).OR.NCONF/100 == 6&
   & .OR.NCONF/100 == 8 )  THEN  

!         1.1 Inverse of diagonal horizontal correlation spectrum

  ALLOCATE (JB_STRUCT%JB_DATA%FGSCNM3D(NFLEVG,0:NCMAX,CVA_DATA%NVA3D))
  WRITE(NULOUT,9990) 'FGSCNM%VOR',SIZE(JB_STRUCT%JB_DATA%FGSCNM3D), &
                              &   SHAPE(JB_STRUCT%JB_DATA%FGSCNM3D)

  ALLOCATE (JB_STRUCT%JB_DATA%FGSCNM2D(0:NCMAX,CVA_DATA%NVA2D))
  WRITE(NULOUT,9990) 'FGSCNM%VOR',SIZE(JB_STRUCT%JB_DATA%FGSCNM2D), &
                              &   SHAPE(JB_STRUCT%JB_DATA%FGSCNM2D)

!         1.2 Inverse square root of non-separable vertical error correls
!             Vorticity, unbalanced mass, divergence, specific humidity.

  IF (.NOT.JB_STRUCT%WJBCONF%LJBWAVELET) THEN
    ALLOCATE(JB_STRUCT%VCORS(JB_STRUCT%CONFIG%N_SPJB_VARS))

    DO JFIELD=1,JB_STRUCT%CONFIG%N_SPJB_VARS
      IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
        IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBLNSP) THEN
!--- (T,ps) are a special case
          ALLOCATE (JB_STRUCT%VCORS(JFIELD)%EVALS(0,0:NSMAX))
          ALLOCATE (JB_STRUCT%VCORS(JFIELD)%EVECS(0,0,0:NSMAX))
        ELSE
          ALLOCATE (JB_STRUCT%VCORS(JFIELD)%EVALS(1,0:NSMAX))
          ALLOCATE (JB_STRUCT%VCORS(JFIELD)%EVECS(1,1,0:NSMAX))
        ENDIF
      ELSE
        IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBT) THEN
!--- (T,ps) are a special case
          ALLOCATE (JB_STRUCT%VCORS(JFIELD)%EVALS(NFLEVG+1,0:NSMAX))
          ALLOCATE (JB_STRUCT%VCORS(JFIELD)%EVECS(NFLEVG+1,NFLEVG+1,0:NSMAX))
        ELSE
          ALLOCATE (JB_STRUCT%VCORS(JFIELD)%EVALS(NFLEVG,0:NSMAX))
          ALLOCATE (JB_STRUCT%VCORS(JFIELD)%EVECS(NFLEVG,NFLEVG,0:NSMAX))
        ENDIF
      ENDIF

      WRITE(NULOUT,9991) 'JB_STRUCT%VCORS(JFIELD)%EVALS',JFIELD, &
                        & SIZE(JB_STRUCT%VCORS(JFIELD)%EVALS), &
                        & SHAPE(JB_STRUCT%VCORS(JFIELD)%EVALS)
      WRITE(NULOUT,9991) 'JB_STRUCT%VCORS(JFIELD)%EVECS',JFIELD, &
                        & SIZE(JB_STRUCT%VCORS(JFIELD)%EVECS), &
                        & SHAPE(JB_STRUCT%VCORS(JFIELD)%EVECS)
    ENDDO
  ENDIF

!         1.3 Definition of the standard errors

  ALLOCATE(JB_STRUCT%JB_DATA%FCEMN3D(NFLEVG,CVA_DATA%NVA3D))
  WRITE(NULOUT,9990) 'JB_STRUCT%JB_DATA%FCEMN3D  ', &
              & SIZE(JB_STRUCT%JB_DATA%FCEMN3D), &
              & SHAPE(JB_STRUCT%JB_DATA%FCEMN3D)

  ALLOCATE(JB_STRUCT%JB_DATA%FCEMN2D(CVA_DATA%NVA2D))
  WRITE(NULOUT,9990) 'JB_STRUCT%JB_DATA%FCEMN2D  ', &
              & SIZE(JB_STRUCT%JB_DATA%FCEMN2D), &
              & SHAPE(JB_STRUCT%JB_DATA%FCEMN2D)

  ALLOCATE(JB_STRUCT%FCEMN%U(NFLEVG))
  ALLOCATE(JB_STRUCT%FCEMN%Z(NFLEVG))
  ALLOCATE(JB_STRUCT%FCEMN%T(NFLEVG))

  ALLOCATE(JB_STRUCT%JB_DATA%FCEIMN(JB_STRUCT%JB_DATA%NOFCEF))
  WRITE(NULOUT,9990) 'JB_STRUCT%JB_DATA%FCEIMN   ', &
             & SIZE(JB_STRUCT%JB_DATA%FCEIMN), &
             & SHAPE(JB_STRUCT%JB_DATA%FCEIMN)

  CALL ALLOCATE_GRIDPOINT_BUFFER ('FCEBUF',JB_STRUCT%JB_DATA%FCEBUF, &
                                & JB_STRUCT%JB_DATA%NOFCEF,1)

!         Jb vertical levels

  IF (JB_STRUCT%CONFIG%L_JBVCOORD) THEN
    CALL ALLOCATE_GRIDPOINT_BUFFER ('GPBUF_JBVCOORD', &
                                  & JB_STRUCT%JB_DATA%GPBUF_JBVCOORD,2*NFLEVG,1)
  ELSE
    NULLIFY(JB_STRUCT%JB_DATA%GPBUF_JBVCOORD%GPBUF)
  ENDIF

  ALLOCATE(JB_STRUCT%JB_DATA%FGMWNE(NGPTOT))
  WRITE(NULOUT,9990) 'JB_STRUCT%JB_DATA%FGMWNE   ', &
               & SIZE(JB_STRUCT%JB_DATA%FGMWNE), &
               & SHAPE(JB_STRUCT%JB_DATA%FGMWNE)
ENDIF

IF( (ABS(NCONF)/100 == 1.AND..NOT.LSIMOB).OR.NCONF/100 == 6&
   & .OR.NCONF/100 == 8 .OR. LSPBSBAL)  THEN  

!         1.4 Definition of the balance constraint

  ALLOCATE(JB_STRUCT%JB_DATA%STPS(NFLEVG+1,2*NFLEVG,0:NSMAX))
  ALLOCATE(JB_STRUCT%JB_DATA%SDIV(NFLEVG,NFLEVG,0:NSMAX))
  WRITE(NULOUT,9990) 'JB_STRUCT%JB_DATA%STPS     ', &
               & SIZE(JB_STRUCT%JB_DATA%STPS)  , &
               & SHAPE(JB_STRUCT%JB_DATA%STPS)
  WRITE(NULOUT,9990) 'JB_STRUCT%JB_DATA%SDIV     ', &
               & SIZE(JB_STRUCT%JB_DATA%SDIV)  , &
               & SHAPE(JB_STRUCT%JB_DATA%SDIV)
  IF (ANY(JB_STRUCT%SPJB_VARS_INFO(:)%IGRIBCODE==NGRBO3)) THEN
    ALLOCATE(JB_STRUCT%JB_DATA%SO3(NFLEVG,NFLEVG,0:NSMAX))
    WRITE(NULOUT,9990) 'JB_STRUCT%JB_DATA%SO3      ', &
               & SIZE(JB_STRUCT%JB_DATA%SO3)   , &
               & SHAPE(JB_STRUCT%JB_DATA%SO3)
  ENDIF
  ALLOCATE(JB_STRUCT%JB_DATA%BFACT1(NSPEC2))
  ALLOCATE(JB_STRUCT%JB_DATA%BFACT2(NSPEC2))
  WRITE(NULOUT,9990) 'JB_STRUCT%JB_DATA%BFACT1   ', &
               & SIZE(JB_STRUCT%JB_DATA%BFACT1), &
               & SHAPE(JB_STRUCT%JB_DATA%BFACT1)
  WRITE(NULOUT,9990) 'JB_STRUCT%JB_DATA%BFACT2   ', &
               & SIZE(JB_STRUCT%JB_DATA%BFACT2), &
               & SHAPE(JB_STRUCT%JB_DATA%BFACT2)

ELSE

  IF (NCONF /= 701) THEN

    NULLIFY(JB_STRUCT%JB_DATA%FCEBUF%GPBUF)
    NULLIFY(JB_STRUCT%JB_DATA%GPBUF_JBVCOORD%GPBUF)
    NULLIFY(JB_STRUCT%FCEMN%U)
    NULLIFY(JB_STRUCT%FCEMN%Z)
    NULLIFY(JB_STRUCT%FCEMN%T)
    NULLIFY(JB_STRUCT%FCEMN%O3)

  ENDIF

ENDIF

!     ------------------------------------------------------------------
!     2. Allocate arrays for background in French OI Canari
!        --------------------------------------------------

IF ( LCANARI ) THEN
  ALLOCATE(ESIG (NFLEVG*2+5,NGPTOT))
  WRITE(NULOUT,9990) 'ESIG     ',SIZE(ESIG),SHAPE(ESIG)
ELSE

  ! ===================================================================
  ! WARNING = WARNING = WARNING = WARNING = WARNING = WARNING
  !
  ! ESIG is a global and SUALGES is called when a covariance matrix is
  ! created in OOPS. This means that the first covariance to be
  ! created will allocate ESIG, and this will then be shared
  ! by all instances. This will result in dangerous, hidden
  ! communication between objects.
  !
  ! WARNING = WARNING = WARNING = WARNING = WARNING = WARNING
  ! ===================================================================

  IF (ALLOCATED(ESIG)) THEN
    WRITE(NULOUT,9990) 'DANGER - ESIG IS ALREADY ALLOCATED!!!!!'
  ELSE
    ALLOCATE(ESIG(1,NGPTOT))
  ENDIF
  WRITE(NULOUT,9990) 'ESIG     ',SIZE(ESIG),SHAPE(ESIG)
ENDIF

!     ------------------------------------------------------------------
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
9991 FORMAT(1X,'ARRAY ',A19,' JFIELD=',I3,' ALLOCATED ',8I8)
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUALGES',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SUALGES
