!     ###########################################################################
SUBROUTINE OI_LST_UPDATE(NDIM,PLAT,PLON,PWATER,PITM,PTSC,PLST,PALT,LPRINT)
!     ###########################################################################
!
!!****  *OI_LST_UPDATE* - update LAKE SURFACE TEMPERATURE field
!!
!!
!!    AUTHOR
!!    ------
!!     M. Homleid
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    16/12/2010
!!
!!****---------------------------------------------------------------------------
!
 USE MODI_OI_HOR_EXTRAPOL_SURF
 USE MODD_SURF_PAR,   ONLY :  XUNDEF
 USE MODD_SURF_ATM_n, ONLY :  NDIM_WATER
!
 IMPLICIT NONE
!
!*     Declaration of arguments
!
 INTEGER,                  INTENT(IN)     :: NDIM     ! dimension of arrays
 REAL,   DIMENSION(NDIM),  INTENT(IN)     :: PLAT     ! latitude of each grid mesh.
 REAL,   DIMENSION(NDIM),  INTENT(IN)     :: PLON     ! longitude of each grid mesh.
 REAL,   DIMENSION(NDIM),  INTENT(IN)     :: PWATER   ! Fraction of water
 REAL,   DIMENSION(NDIM),  INTENT(IN)     :: PITM     ! CANARI land sea mask
 REAL,   DIMENSION(NDIM),  INTENT(IN)     :: PTSC     ! Climatological Surface Temperature 
 REAL,   DIMENSION(NDIM),  INTENT(INOUT)  :: PLST     ! Lake Surface Temperature 
 REAL,   DIMENSION(NDIM),  INTENT(IN)     :: PALT     ! Altitude 
!
 LOGICAL,                  INTENT(IN)     :: LPRINT 
 INTEGER                                  :: I,J
 REAL,    DIMENSION(:), ALLOCATABLE       :: ZLST
 REAL,    DIMENSION(:), ALLOCATABLE       :: ZLSTINC
 LOGICAL, DIMENSION(:), ALLOCATABLE       :: OINTERP_LST
!
 IF ( NDIM_WATER .EQ. 0 ) RETURN
!
 ALLOCATE (OINTERP_LST(NDIM))
 ALLOCATE (ZLST(NDIM))
 ALLOCATE (ZLSTINC(NDIM))
!

 ZLSTINC(:)     =  0.0
 WHERE ( PLST(:)/=XUNDEF )
   ZLSTINC(:) = PLST(:)
 END WHERE
 OINTERP_LST(:) = .FALSE.
!
!*     PLST updated from LAND values of climatological TS
!
 DO I=1,NDIM
   IF (PLST(I)/=XUNDEF) THEN
     IF (PTSC(I)/=XUNDEF .AND. PITM(I) > 0.5 ) THEN
       PLST(I) = PTSC(I)
     ELSE
       OINTERP_LST(I) = .TRUE.
       PLST(I) = XUNDEF
     ENDIF
   ENDIF
 ENDDO
!
!*     Extrapolation
!
 ZLST(:) = PLST(:)
 CALL OI_HOR_EXTRAPOL_SURF(NDIM,PLAT,PLON,ZLST,PLAT,PLON,PLST,OINTERP_LST,PALT)

 WHERE ( PLST(:)/=XUNDEF )
   ZLSTINC(:) = PLST(:) - ZLSTINC(:)
 END WHERE
 print *,'Mean LST increments over WATER ',SUM(ZLSTINC,PWATER > 0.)/NDIM_WATER

!
!*     Print values produced by OI_HO_EXTRAPOL_SURF
!
 IF (LPRINT) THEN
   DO I=1,NDIM
    IF (OINTERP_LST(I)) THEN
      PRINT *,'Lake surface temperature set to ',PLST(I),'from nearest neighbour at I=',I
    ENDIF
   ENDDO
 ENDIF
!
 DEALLOCATE (OINTERP_LST)
 DEALLOCATE (ZLST)
 DEALLOCATE (ZLSTINC)
!**---------------------------------------------------------------------
RETURN
END SUBROUTINE OI_LST_UPDATE
