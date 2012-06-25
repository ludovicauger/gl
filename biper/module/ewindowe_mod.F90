MODULE EWINDOWE_MOD

CONTAINS

SUBROUTINE EWINDOWE(KDLUN,KDLUX,KDLW,KDGUN,KDGUX,KDGW,&
 & KSTART,KDLSM,KDGSA,KDGEN,KNUBI,PWORK, &
 & PSCAL,LDBIX,LDBIY)  

!   purpose  :
!   --------
!     Make boyd periodic extension.

!    *CALL* *EWINDOWE(KDLUN,KDLUX,KDGUN,KDGUX,KDLW,KDGW,KSTART,KDLSM,
!    S  KDGSA,KDGEN,KNUBI,PWORK,PSCAL,LDBIX,LDBIY)

!      externals :
!      ----------
!             None

!      explicit arguments :
!      ------------------
!     KDLUN  : lower bound for the x (or longitude) dimension
!              of the gridpoint array
!     KDLUX  : upper bound for the x (or longitude) dimension
!              of  C U I U P.  
!     KDLW   : upper bound for the x (or longitude) dimension
!              of the gridpoint array on P
!     KDGUN  : lower bound for the y (or latitude) dimension
!              of the gridpoint array
!     KDGUX  : upper bound for the y (or latitude) dimension
!              of the gridpoint array on C U I U P
!     KDGW   : upper bound for the y (or latitude) dimension
!              of  C U I.
!     KSTART : first dimension in x direction of g-p array
!     KDLSM  : last dimension in x direction of g-p array
!     KDGSA  : first dimension in y of g-p array
!     KDGEN  : last dimension in y of g-p array
!     KNUBI  : number of levels to biperiodicise
!     PWORK  : gridpoint array on C U I U P.
!     PSCAL  : window function scaling  parameter
!     LDBIX  : .TRUE. windowing  in x direction  ( and vice versa )
!     LDBIY  : .TRUE. windowing  in y direction  ( and vice versa )


!      references :
!      ----------

!      author : Fabrice Voitus and Piet Termonia, 07/2009
!      ------
!      
!      modification :
!         Daan Degrauwe    02/2012    Cleaned and generalized
!         S. Martinez      03/2012    Calls to ERF under CPP key __PGI
!                                     (ERF function is not intrinsic with PGI)
!
!      -----------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN    ,ONLY : NULOUT

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLW 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGW 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWORK(KSTART:KDLSM,KNUBI,KDGSA:KDGEN) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLSM 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGSA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUBI 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSCAL 
LOGICAL           ,INTENT(IN)    :: LDBIX 
LOGICAL           ,INTENT(IN)    :: LDBIY  
LOGICAL :: LLWIX
LOGICAL :: LLWIY

!      FERF function
!      -------------

#ifdef __PGI
REAL(KIND=JPRB), EXTERNAL :: ERF
#endif

!      scalars
!     --------

INTEGER(KIND=JPIM) :: IENDX, IENDY, JFL, JLAT, JLON
INTEGER(KIND=JPIM) :: IWX, ILWX, IRWX, IWY, ILWY, IRWY
REAL(KIND=JPRB) :: ZI, ZJ, ZK, ZL  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     local arrays :
!     ------------

REAL(KIND=JPRB)  :: ZBELX(KDLW)
REAL(KIND=JPRB)  :: ZBELY(KDGW)

!*         1. Boyd Bi-periodic Extension Method.
!             ---------------------------------

IF (LHOOK) CALL DR_HOOK('EWINDOWE',0,ZHOOK_HANDLE)

IF ((.NOT.LDBIX).AND.(.NOT.LDBIY)) THEN
  IF (LHOOK) CALL DR_HOOK('EWINDOWE',1,ZHOOK_HANDLE)
  RETURN
ENDIF


!   Bell window functions :
!   ---------------------

IF (LDBIX) THEN
  DO JLON=1,KDLW
    ! variable between -1 and 1
    ZJ=REAL(-KDLW-1+2*JLON,JPRB)/(KDLW+1)
    ZL=ZJ/SQRT(1.0_JPRB-(ZJ*ZJ))
#ifdef __PGI
    ZBELX(JLON)=(1.0_JPRB+ERF(REAL(PSCAL*ZL)))/2.0_JPRB
#else
    ZBELX(JLON)=(1.0_JPRB+ERF(PSCAL*ZL))/2.0_JPRB
#endif
  ENDDO
ELSE
  ZBELX=1._JPRB
ENDIF

IF (LDBIY) THEN
  DO JLAT=1,KDGW
    ! variable between -1 and 1
    ZJ=REAL(-KDGW-1+2*JLAT,JPRB)/(KDGW+1)
    ZL=ZJ/SQRT(1.0_JPRB-(ZJ*ZJ))
#ifdef __PGI
    ZBELY(JLAT)=(1.0_JPRB+ERF(REAL(PSCAL*ZL)))/2.0_JPRB
#else
    ZBELY(JLAT)=(1.0_JPRB+ERF(PSCAL*ZL))/2.0_JPRB
#endif
  ENDDO
ELSE
  ZBELY=1._JPRB
ENDIF


!    Windowing on P+G-zone :
!    --------------------

DO JFL = 1, KNUBI
  
  ! X-direction
  DO JLAT=KDGUN-KDLW,KDGUX+KDLW
    DO JLON=1,KDLW
      PWORK(KDLUX+JLON,JFL,JLAT) = ZBELX(JLON)*PWORK(KDLUN-KDLW+JLON-1,JFL,JLAT)+&
       & (1.0_JPRB-ZBELX(JLON))*PWORK(KDLUX+JLON,JFL,JLAT)
    ENDDO
  ENDDO 
  
  ! Y-direction  
  DO JLON=KDLUN,KDLUX+KDLW
    DO JLAT=1,KDGW
      PWORK(JLON,JFL,KDGUX+JLAT) = ZBELY(JLAT)*PWORK(JLON,JFL,KDGUN-KDGW+JLAT-1)+&
       & (1.0_JPRB-ZBELY(JLAT))*PWORK(JLON,JFL,KDGUX+JLAT)
    ENDDO 
  ENDDO 

ENDDO

IF (LHOOK) CALL DR_HOOK('EWINDOWE',1,ZHOOK_HANDLE)

END SUBROUTINE EWINDOWE

END MODULE EWINDOWE_MOD
