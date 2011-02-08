!###################
MODULE MODE_TRIP_INIT
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!###################
!
!!****  *MODE_TRIP_INIT*
!!
!!    PURPOSE
!!    -------
!    
!      The purpose of this routine is to store here all routines 
!      used by INIT_TRIP.
!
!!
!!**  IMPLICIT ARGUMENTS
!!    ------------------
!!       NONE          
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!	B. Decharme       * Meteo France *
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    15/04/08
!--------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
  INTERFACE SETNEXT
      MODULE PROCEDURE SETNEXT
  END INTERFACE

  INTERFACE SETAREA
      MODULE PROCEDURE SETAREA
  END INTERFACE
  
  INTERFACE SETLEN
      MODULE PROCEDURE SETLEN
  END INTERFACE
!
  INTERFACE SETFLOODV
      MODULE PROCEDURE SETFLOODV          
  END INTERFACE
!
!-------------------------------------------------------------------------------
!
CONTAINS
!-------------------------------------------------------------------------------
!
!     #############################################################
      SUBROUTINE SETNEXT(KLON,KLAT,KGRCN,KNEXTX,KNEXTY,GMLON,GMLAT)
!     #############################################################
!
!!    PURPOSE
!!    -------
!    
!     set the destination grid point
!
!     (i, j) ===>  (inextx(i,j), inexty(i,j))
!     at river mouth : pointing itself
!     at sea         : 0
!
USE MODE_TRIP_FUNCTION
!
IMPLICIT NONE
!
!*      declarations of arguments
!
INTEGER, INTENT(IN)                    :: KLON, KLAT
!
INTEGER, DIMENSION(:,:), INTENT(INOUT) :: KGRCN
!
INTEGER, DIMENSION(:,:), INTENT(OUT)   :: KNEXTX, KNEXTY
!
LOGICAL, INTENT(IN), OPTIONAL          :: GMLON,GMLAT
!
!*      declarations of local variables
!
INTEGER :: I, J, K
!
!*      procedure
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODE_TRIP_INIT:SETNEXT',0,ZHOOK_HANDLE)
IF(PRESENT(GMLON))THEN
IF(GMLON)THEN
  DO J=1,KLAT
     IF(KGRCN(KLON,J)==2..OR.KGRCN(KLON,J)==3.OR.KGRCN(KLON,J)==4.)KGRCN(KLON,J)=9
     IF(KGRCN(   1,J)==6..OR.KGRCN(   1,J)==7.OR.KGRCN(   1,J)==8.)KGRCN(   1,J)=9     
  ENDDO
ENDIF
ENDIF
!
IF(PRESENT(GMLAT))THEN
IF(GMLAT)THEN
  DO I=1,KLON
     IF(KGRCN(I,   1)==4..OR.KGRCN(I,   1)==5.OR.KGRCN(I,   1)==6.)KGRCN(I,   1)=9
     IF(KGRCN(I,KLAT)==1..OR.KGRCN(I,KLAT)==2.OR.KGRCN(I,KLAT)==8.)KGRCN(I,KLAT)=9     
  ENDDO
ENDIF
ENDIF
!
DO I=1,KLON
   DO J=1,KLAT
!
      K=KGRCN(I,J)
!
      IF((K>=1).AND.(K<=8))THEN              
        KNEXTX(I,J)=IRNXTX(I,KLON,K)
        KNEXTY(I,J)=IRNXTY(J,KLAT,K)        
      ELSEIF(K==9.OR.K==12)THEN     
        KNEXTX(I,J)=I
        KNEXTY(I,J)=J       
      ELSE             
        KNEXTX(I,J)=0
        KNEXTY(I,J)=0       
      ENDIF
!
   ENDDO
ENDDO
!
IF (LHOOK) CALL DR_HOOK('MODE_TRIP_INIT:SETNEXT',1,ZHOOK_HANDLE)
END SUBROUTINE SETNEXT
!
!-------------------------------------------------------------------------------
!
!     #################################################
      SUBROUTINE SETAREA(KLAT,PLATMIN,PRES,PAREA)
!     #################################################
!
!!    PURPOSE
!!    -------
!    
!     set area [m²] of each grid box
!
USE MODD_TRIP_PAR, ONLY : XPI_T, XRAD_T
!
IMPLICIT NONE
!
!*      declarations of arguments
!
INTEGER, INTENT(IN)                :: KLAT
REAL, INTENT(IN)                   :: PRES
REAL, INTENT(IN)                   :: PLATMIN
!
REAL, DIMENSION(:,:), INTENT(OUT)  :: PAREA
!
!*      declarations of local variables
!
REAL    :: ZDLAT, ZDLON, ZLAT
!
INTEGER :: I, J, K
!
!*      procedure
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODE_TRIP_INIT:SETAREA',0,ZHOOK_HANDLE)
ZDLON=PRES
ZDLAT=PRES
!
ZLAT=PLATMIN-(PRES/2.)
!
DO J=1,KLAT
!
   ZLAT=ZLAT+PRES
!
   PAREA(:,J) = XRAD_T**2 * XPI_T/180.*(ZDLON)              &
     * (SIN((ZLAT+ZDLAT/2.)*XPI_T/180.)-SIN((ZLAT-ZDLAT/2.)*XPI_T/180.))
!
ENDDO
!
IF (LHOOK) CALL DR_HOOK('MODE_TRIP_INIT:SETAREA',1,ZHOOK_HANDLE)
END SUBROUTINE SETAREA
!
!-------------------------------------------------------------------------------
!
!     #############################################################
      SUBROUTINE SETLEN(KLON,KLAT,KGRCN,KNEXTX,KNEXTY,PRATMED,PLEN)
!     #############################################################
!
!!    PURPOSE
!!    -------
!    
!     length from (i, j) to the destination in [m]
!     river mouth : distance to 1 grid north
!     sea         : 0.0
!
!
USE MODE_TRIP_FUNCTION
!
IMPLICIT NONE
!
!*      declarations of arguments
!
INTEGER, INTENT(IN)                 :: KLON, KLAT
REAL, INTENT(IN)                    :: PRATMED
!
INTEGER, DIMENSION(:,:), INTENT(IN) :: KGRCN
!
INTEGER, DIMENSION(:,:), INTENT(IN) :: KNEXTX, KNEXTY
!
REAL, DIMENSION(:,:), INTENT(OUT)   :: PLEN
!
!*      declarations of local variables
!
REAL    :: ZLON, ZLAT, ZLON_N, ZLAT_N
!
INTEGER :: I, J, K
!
!*      procedure
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODE_TRIP_INIT:SETLEN',0,ZHOOK_HANDLE)
ZLON=0.0
ZLAT=0.0
!
DO J=1,KLAT
!
   ZLAT=GETLAT(KLAT-J+1,KLAT)
!
   DO I=1,KLON
!
      ZLON=GETLON(I,KLON)
!
      IF(KGRCN(I,J)>=1.AND.KGRCN(I,J)<=8)THEN
        ZLON_N = GETLON(KNEXTX(I,J),KLON)
        ZLAT_N = GETLAT(KLAT-KNEXTY(I,J)+1,KLAT)
        PLEN(I,J) = GIVELEN(ZLON,ZLAT,ZLON_N,ZLAT_N) * 1000.0
      ELSEIF(KGRCN(I,J)==9.OR.KGRCN(I,J)==12)THEN
        ZLAT_N = GETLAT(KLAT-(J-1)+1,KLAT)
        PLEN(I,J) = GIVELEN(ZLON,ZLAT,ZLON,ZLAT_N) * 1000.0
      ELSE
        PLEN(I,J) = 0.0
      ENDIF
!
   ENDDO
!   
ENDDO
!
PLEN=PLEN*PRATMED
!
IF (LHOOK) CALL DR_HOOK('MODE_TRIP_INIT:SETLEN',1,ZHOOK_HANDLE)
END SUBROUTINE SETLEN
!
!-------------------------------------------------------------------------------
!
!     #############################################################
      SUBROUTINE SETFLOODV(PAREA,PTAB_F,PTAB_H,PTAB_VF)
!     #############################################################
!
!!    PURPOSE
!!    -------
!    
!     Compute the flood volume function using the gtopo30 dat
!
!
USE MODD_TRIP_PAR, ONLY : XTRIP_UNDEF,XRHOLW_T
!
IMPLICIT NONE
!
!*      declarations of arguments
!
REAL, DIMENSION(:,:), INTENT(IN)     :: PAREA
!
REAL, DIMENSION(:,:,:), INTENT(IN)   :: PTAB_H
REAL, DIMENSION(:,:,:), INTENT(IN)   :: PTAB_F
REAL, DIMENSION(:,:,:), INTENT(OUT)  :: PTAB_VF
!
!*      declarations of local variables
!
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZFCUM
!
INTEGER :: I, J, IDIMTAB
!
!*      procedure
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODE_TRIP_INIT:SETFLOODV',0,ZHOOK_HANDLE)
IDIMTAB=SIZE(PTAB_F,3)
!
WHERE(PTAB_F(:,:,1)/=XTRIP_UNDEF)
      PTAB_VF(:,:,1) = PTAB_H(:,:,1)*PTAB_F(:,:,1) * PAREA(:,:) * XRHOLW_T
ELSEWHERE
      PTAB_VF(:,:,1) = XTRIP_UNDEF
ENDWHERE
!
DO I=2,IDIMTAB
!
   WHERE(PTAB_F(:,:,I)/=XTRIP_UNDEF)
!
         PTAB_VF(:,:,I) = PTAB_F (:,:,I)*(PTAB_H(:,:,I)-PTAB_H(:,:,I-1)) &
                        - ((PTAB_F (:,:,I)-PTAB_F (:,:,I-1))*(PTAB_H(:,:,I)-PTAB_H(:,:,I-1)))/2.
!
         PTAB_VF(:,:,I) = PTAB_VF(:,:,I-1) + PTAB_VF(:,:,I) * PAREA(:,:) * XRHOLW_T
!         
   ELSEWHERE
!
         PTAB_VF(:,:,I) = XTRIP_UNDEF
!
   ENDWHERE
!
ENDDO
!
IF (LHOOK) CALL DR_HOOK('MODE_TRIP_INIT:SETFLOODV',1,ZHOOK_HANDLE)
END SUBROUTINE SETFLOODV
!
!-------------------------------------------------------------------------------
!
END MODULE MODE_TRIP_INIT      
