      SUBROUTINE ARO_GROUND_DIAG( KBL, KGPCOMP, LD_NBLOCKTOT, KLON, KST, KEND, &
           & PZS, PUN, PVN, &
           & PQS, PGZ0, PGZ0H, PT2M, PQ2M, PRH2M, PU10M, PV10M, PFCLL, PFCLN )

!!****  *AC_GROUND_PARAM*  

!!    PURPOSE
!!    -------
!      Get surface diagnostics for ALADIN/ARPEGE 

!!**  METHOD
!!    ------

!!    EXTERNAL
!!    --------

!!    IMPLICIT ARGUMENTS
!!    ------------------

!!    REFERENCE
!!    ---------

!!    AUTHOR
!!    ------
!!	L. Kraljevic          * Meteo-France *

!!    MODIFICATIONS
!!    -------------
!!      Original    08/2006 
!       F. Bouyssel 05/2007 Use of PZS, PU, PV, PRH2M, PFCLL, PFCLN
!       M. Jidane   08/2008 Z0 and Z0H recovery from the various tiles
!-------------------------------------------------------------------------------

!*       0.     DECLARATIONS
!               ------------

USE MODD_SURF_PAR,     ONLY :  XUNDEF

USE MODD_CONF,         ONLY : CPROGRAM

USE MODD_CSTS,         ONLY : XG, XTT
USE MODD_PREP,         ONLY : XT_CLIM_GRAD
USE MODD_IO_SURF_ARO,  ONLY : NI, NJ, NPROMA, NBLOCK, &
                              NBLOCKTOT, NKPROMA, NINDX1, NINDX2

USE MODI_GET_SURF_VAR_n
USE MODI_GET_FLUX_n

IMPLICIT NONE

!*      0.1    declarations of arguments

LOGICAL,                 INTENT(IN):: LD_NBLOCKTOT
 
INTEGER,                 INTENT(IN)  :: KBL       ! NPROMA-packat number
INTEGER,                 INTENT(IN)  :: KGPCOMP
INTEGER,                 INTENT(IN)  :: KLON      ! horizontal dimension
INTEGER,                 INTENT(IN)  :: KST       ! start of physical values
INTEGER,                 INTENT(IN)  :: KEND      ! end of physical values

REAL, DIMENSION(KLON),   INTENT(IN)  :: PZS       ! orography (of atmospheric model) 
REAL, DIMENSION(KLON),   INTENT(IN)  :: PUN       ! zonal wind at lowest model level
REAL, DIMENSION(KLON),   INTENT(IN)  :: PVN       ! meridional wind at lowest model level

REAL, DIMENSION(KLON),   INTENT(OUT) :: PQS       ! surface humidity
REAL, DIMENSION(KLON),   INTENT(OUT) :: PGZ0      ! rougness lenght for momentum
REAL, DIMENSION(KLON),   INTENT(OUT) :: PGZ0H     ! rouhness length for heat 
REAL, DIMENSION(KLON),   INTENT(OUT) :: PT2M      ! temperature at 2m 
REAL, DIMENSION(KLON),   INTENT(OUT) :: PQ2M      ! specific humidity at 2m 
REAL, DIMENSION(KLON),   INTENT(OUT) :: PRH2M     ! relative humidity at 2m 
REAL, DIMENSION(KLON),   INTENT(OUT) :: PU10M     ! zonal wind at 2m
REAL, DIMENSION(KLON),   INTENT(OUT) :: PV10M     ! meridional wind at 2m
REAL, DIMENSION(KLON),   INTENT(OUT) :: PFCLL     ! flux de chaleur latente (liquide)
REAL, DIMENSION(KLON),   INTENT(OUT) :: PFCLN     ! flux de chaleur latente (solide)

!-------------------------------------------------------------------------------

!*      0.2    declarations of local variables
!              -------------------------------

!* Atmospheric variables
!  ---------------------

!            suffix 'A' stands for atmospheric variable at first model level

!* Dimensions
!  ----------

INTEGER :: IIB  ! physical boundary
INTEGER :: IIE  ! physical boundary
INTEGER :: IJB  ! physical boundary
INTEGER :: IJE  ! physical boundary

INTEGER :: JI   ! loop counter
 
INTEGER :: IBLOCN,IBLOCX ! first and last index in an NPROMA-packet

!* Arrays put in 1D vectors
!  ------------------------

REAL, DIMENSION(KLON)    :: ZZS
REAL, DIMENSION(KLON)    :: ZZ0_SEA, ZZ0_WATER, ZZ0_NATURE, ZZ0_TOWN
REAL, DIMENSION(KLON)    :: ZZ0H_SEA, ZZ0H_WATER, ZZ0H_NATURE, ZZ0H_TOWN
REAL, DIMENSION(KLON)    :: ZQS_SEA
REAL, DIMENSION(KLON)    :: ZQS_WATER
REAL, DIMENSION(KLON)    :: ZQS_NATURE
REAL, DIMENSION(KLON)    :: ZQS_TOWN
REAL, DIMENSION(KLON)    :: ZSEA
REAL, DIMENSION(KLON)    :: ZWATER
REAL, DIMENSION(KLON)    :: ZNATURE
REAL, DIMENSION(KLON)    :: ZTOWN
REAL, DIMENSION(KLON)    :: ZRN
REAL, DIMENSION(KLON)    :: ZH
REAL, DIMENSION(KLON)    :: ZLE
REAL, DIMENSION(KLON)    :: ZGFLUX
REAL, DIMENSION(KLON)    :: Z0EFF
REAL, DIMENSION(KLON)    :: ZDELT
REAL, DIMENSION(KLON)    :: ZU10M
REAL, DIMENSION(KLON)    :: ZV10M
REAL, DIMENSION(KLON)    :: ZVMODN
REAL, DIMENSION(KLON)    :: ZVMOD10

!-------------------------------------------------------------------------------

!*CALL GET_INDICE_ll (IIB,IJB,IIE,IJE)

IIB=1
IIE=KLON
IJE=1

IF (LD_NBLOCKTOT) THEN
   IBLOCN=1
   IBLOCX=NBLOCKTOT
ELSE
   IBLOCN=KBL
   IBLOCX=KBL
ENDIF

DO NBLOCK = IBLOCN, IBLOCX 
  NINDX1=1+(NBLOCK-IBLOCN)*NPROMA
  NINDX2=MIN((NBLOCK+1-IBLOCN)*NPROMA,KGPCOMP-(NBLOCK-1)*NPROMA)
  NKPROMA=NINDX2-NINDX1+1

  CALL GOTO_SURFEX(NBLOCK)
 
  CALL DIAG_SURF_ATM_n(CPROGRAM)

  CALL GET_SURF_VAR_n(CPROGRAM,NKPROMA, PZS=ZZS(NINDX1:NINDX2), &
     PZ0=PGZ0(NINDX1:NINDX2),PZ0H=PGZ0H(NINDX1:NINDX2),  PZ0EFF=Z0EFF(NINDX1:NINDX2),&
     PZ0_SEA    =ZZ0_SEA(NINDX1:NINDX2),     PZ0_WATER =ZZ0_WATER(NINDX1:NINDX2),& 
     PZ0_NATURE =ZZ0_NATURE(NINDX1:NINDX2),  PZ0_TOWN  =ZZ0_TOWN(NINDX1:NINDX2),&
     PZ0H_SEA   =ZZ0H_SEA(NINDX1:NINDX2),    PZ0H_WATER=ZZ0H_WATER(NINDX1:NINDX2),& 
     PZ0H_NATURE=ZZ0H_NATURE(NINDX1:NINDX2), PZ0H_TOWN =ZZ0H_TOWN(NINDX1:NINDX2),&
     PQS_SEA    =ZQS_SEA(NINDX1:NINDX2),     PQS_WATER =ZQS_WATER(NINDX1:NINDX2),& 
     PQS_NATURE =ZQS_NATURE(NINDX1:NINDX2),  PQS_TOWN  =ZQS_TOWN(NINDX1:NINDX2),&
     PSEA=ZSEA(NINDX1:NINDX2), PWATER=ZWATER(NINDX1:NINDX2), &
     PNATURE=ZNATURE(NINDX1:NINDX2),  PTOWN=ZTOWN(NINDX1:NINDX2) )
   
  CALL GET_FLUX_n(CPROGRAM, NKPROMA, ZRN(NINDX1:NINDX2), ZH(NINDX1:NINDX2),&
     ZLE(NINDX1:NINDX2), ZGFLUX(NINDX1:NINDX2), PT2M(NINDX1:NINDX2), &
     PQ2M(NINDX1:NINDX2), PRH2M(NINDX1:NINDX2), ZU10M(NINDX1:NINDX2), &
     ZV10M(NINDX1:NINDX2))

! #############################################################################
! Au lieu de faire juste une moyenne lineaire de ces champs,
! il vaudrait mieux, pour QS, passer par une moyenne des flux de chaleur et faire 
! la derive ensuite, et pour les Z0 une loi en log ...
!
  PGZ0(NINDX1:NINDX2) = ZSEA   (NINDX1:NINDX2)*ZZ0_SEA   (NINDX1:NINDX2) + &
                      & ZWATER (NINDX1:NINDX2)*ZZ0_WATER (NINDX1:NINDX2) + &
                      & ZNATURE(NINDX1:NINDX2)*ZZ0_NATURE(NINDX1:NINDX2) + &
                      & ZTOWN  (NINDX1:NINDX2)*ZZ0_TOWN  (NINDX1:NINDX2) 

  PGZ0H(NINDX1:NINDX2) = ZSEA   (NINDX1:NINDX2)*ZZ0H_SEA   (NINDX1:NINDX2) + &
                       & ZWATER (NINDX1:NINDX2)*ZZ0H_WATER (NINDX1:NINDX2) + &
                       & ZNATURE(NINDX1:NINDX2)*ZZ0H_NATURE(NINDX1:NINDX2) + &
                       & ZTOWN  (NINDX1:NINDX2)*ZZ0H_TOWN  (NINDX1:NINDX2) 

  PQS(NINDX1:NINDX2) = ZSEA   (NINDX1:NINDX2)*ZQS_SEA   (NINDX1:NINDX2) + &
                     & ZWATER (NINDX1:NINDX2)*ZQS_WATER (NINDX1:NINDX2) + &
                     & ZNATURE(NINDX1:NINDX2)*ZQS_NATURE(NINDX1:NINDX2) + &
                     & ZTOWN  (NINDX1:NINDX2)*ZQS_TOWN  (NINDX1:NINDX2) 
! #############################################################################

  PT2M(NINDX1:NINDX2) = PT2M(NINDX1:NINDX2) + &
     (PZS(NINDX1:NINDX2) - ZZS(NINDX1:NINDX2)) * XT_CLIM_GRAD
  
  ZVMODN (NINDX1:NINDX2) = SQRT( PUN  (NINDX1:NINDX2)**2 + PVN  (NINDX1:NINDX2)**2 )
  ZVMOD10(NINDX1:NINDX2) = SQRT( ZU10M(NINDX1:NINDX2)**2 + ZV10M(NINDX1:NINDX2)**2 )
  WHERE (ZVMODN(NINDX1:NINDX2)>0.)
    PU10M(NINDX1:NINDX2) = PUN(NINDX1:NINDX2) * ZVMOD10(NINDX1:NINDX2) / ZVMODN(NINDX1:NINDX2)
    PV10M(NINDX1:NINDX2) = PVN(NINDX1:NINDX2) * ZVMOD10(NINDX1:NINDX2) / ZVMODN(NINDX1:NINDX2)
  END WHERE

  PGZ0 (NINDX1:NINDX2) = XG * PGZ0 (NINDX1:NINDX2)
  PGZ0H(NINDX1:NINDX2) = XG * PGZ0H(NINDX1:NINDX2)

  ZDELT(NINDX1:NINDX2) = MAX(0.0, SIGN(1.0,XTT-PT2M(NINDX1:NINDX2)) )
  PFCLL(NINDX1:NINDX2) = - ZLE(NINDX1:NINDX2) * ( 1.0 - ZDELT(NINDX1:NINDX2) )
  PFCLN(NINDX1:NINDX2) = - ZLE(NINDX1:NINDX2) * ZDELT(NINDX1:NINDX2)
  
ENDDO

!  In E zone

WHERE (PT2M(:) == 0.)
    PQS  (:) = 0.0
    PGZ0 (:) = 1.0
    PGZ0H(:) = 0.1
    PT2M (:) = XTT
    PQ2M (:) = 0.0
    PRH2M(:) = 0.0
    PU10M(:) = 0.0
    PV10M(:) = 0.0
    PFCLL(:) = 0.0
    PFCLN(:) = 0.0
END WHERE

! Rotate the wind components (not done now)

END SUBROUTINE ARO_GROUND_DIAG
