SUBROUTINE HIRS_CLD(KMXBDY,PBT_FG,KCHL)

USE PARKIND1  ,ONLY : JPIM     ,JPRB 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
 
!**** SUBROUTINE HIRS_CLD CLOUD CHANNEL FLAG FOR HIRS SATELLITE DATA

!          G KELLY           ECMWF          18/01/2002
 
!*    PURPOSE
!     -------

!        calculate cloud in hirs co2 channels 1-8 and use to q/c other hirs chs

!**   INTERFACE
!     ---------

!     ***CALL*HIRS_CLD(KMXBDY,PBT_FG,KCHL)

!     WHERE KMXBDY     = Maximum number of channels
!           PBT_FG      = first guess departures          
!           KCHL       = array of hirs cloud flags
       
!        HIRS_CLD IS CALLED BY SUBROUTINE HRETR

!*    METHOD

!       uses gradients of departures from top 15 mircon chs to determine cloud layer
!       (   channels 1-8 ) . It is assumed no cloud present in channels 1 2 .

!*    EXTERNALS
!     ---------
!     none
!
!     MODIFICATIONS
!     -------------
!
!     14/07/2006    Niels Bormann         Move to HRETR, KMXBDY argument

!     ------------------------------------------------------------------
IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)      :: KMXBDY
REAL(KIND=JPRB)   ,INTENT(IN)      :: PBT_FG(KMXBDY) 
INTEGER(KIND=JPIM),INTENT(OUT)     :: KCHL(KMXBDY) 

REAL(KIND=JPRB) ,DIMENSION(KMXBDY) :: Z_PBT_CD
REAL(KIND=JPRB)                    :: ZSIGLIM
REAL(KIND=JPRB) ,DIMENSION(KMXBDY) :: ZZSIG                         
REAL(KIND=JPRB)    ,DIMENSION(KMXBDY):: ZSIG                          
REAL(KIND=JPRB)    ,DIMENSION(15) :: ZSIGX = (/   1.39,  0.25,  0.26,  0.26,  0.29,  0.38, &
 & 0.50,  0.84, 1.13,   0.79,   1.18,   1.52 , 0.60,   0.33,   0.34 /)   
INTEGER(KIND=JPIM)                :: JJ
INTEGER(KIND=JPIM)                :: ICHC
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!   error of radS

IF (LHOOK) CALL DR_HOOK('HIRS_CLD',0,ZHOOK_HANDLE)
ZSIGLIM=3
ZSIG=2.
DO JJ=1,15
  ZSIG(JJ) = ZSIGLIM*ZSIGX(JJ)    
ENDDO

ZZSIG=-ZSIG

! normalize departures

DO JJ=1,KMXBDY

  KCHL(JJ)=0
  IF( JJ > 1 .AND. JJ <= 15) &
   & Z_PBT_CD(JJ)=PBT_FG(JJ)/(ZSIG(JJ)/ZSIGLIM)-PBT_FG(JJ-1)/(ZSIG(JJ-1)/ZSIGLIM)  

ENDDO

! determine cloud channel clear               

ICHC = 3

IF(PBT_FG(2) > ZZSIG(2)    .AND. PBT_FG(2) < ZSIG(2) .AND.  &
 & Z_PBT_CD(3) > -1.5       .AND. Z_PBT_CD(3) < 1.5    .AND.  &
 & PBT_FG(3) > ZZSIG(3)    .AND. PBT_FG(3) < ZSIG(3)  ) ICHC = 4  

IF(PBT_FG(2) > ZZSIG(2) .AND. PBT_FG(2) < ZSIG(2) .AND.  &
 & PBT_FG(3) > ZZSIG(3) .AND. PBT_FG(3) < ZSIG(3) .AND. &
 & Z_PBT_CD(4) > -1.5    .AND. Z_PBT_CD(4) < 1.5    .AND.  &
 & PBT_FG(4) > ZZSIG(4) .AND. PBT_FG(4) < ZSIG(4)  ) ICHC  = 5  

IF(PBT_FG(3) > ZZSIG(3) .AND. PBT_FG(3) < ZSIG(3) .AND. &
 & PBT_FG(4) > ZZSIG(4) .AND. PBT_FG(4) < ZSIG(4) .AND. &
 & Z_PBT_CD(5) > -1.5    .AND. Z_PBT_CD(5) < 1.5    .AND.  &
 & PBT_FG(5) > ZZSIG(5) .AND. PBT_FG(5) < ZSIG(5)  ) ICHC  = 6  

IF(PBT_FG(4) > ZZSIG(4) .AND. PBT_FG(4) < ZSIG(4) .AND. &
 & PBT_FG(5) > ZZSIG(5) .AND. PBT_FG(5) < ZSIG(5) .AND. &
 & Z_PBT_CD(6) > -1.5    .AND. Z_PBT_CD(6) < 1.5    .AND.  &
 & PBT_FG(6) > ZZSIG(6) .AND. PBT_FG(6) < ZSIG(6)  ) ICHC  = 7  

IF(PBT_FG(5) > ZZSIG(5) .AND. PBT_FG(5) < ZSIG(5) .AND. &
 & PBT_FG(6) > ZZSIG(6) .AND. PBT_FG(6) < ZSIG(6) .AND. &
 & Z_PBT_CD(7) > -1.5    .AND. Z_PBT_CD(7) < 1.5    .AND.  &
 & PBT_FG(7) > ZZSIG(7) .AND. PBT_FG(7) < ZSIG(7)  ) ICHC  = 8   

IF(PBT_FG(6) > ZZSIG(6) .AND. PBT_FG(6) < ZSIG(6) .AND. &
 & PBT_FG(7) > ZZSIG(7) .AND. PBT_FG(7) < ZSIG(7) .AND. &
 & Z_PBT_CD(8) > -1.5    .AND. Z_PBT_CD(8) < 1.5    .AND.  &
 & PBT_FG(8) > ZZSIG(8) .AND. PBT_FG(8) < ZSIG(8)  ) ICHC  = 9   

DO JJ=1,8 
  IF(JJ >=   ICHC )KCHL(JJ)=1
ENDDO 
! cloud settings for non 15 micron channels other than surface channel

KCHL( 9)=KCHL(8)
KCHL(10)=KCHL(8)
KCHL(11)=KCHL(7)
KCHL(12)=KCHL(5)
KCHL(13)=KCHL(8)
KCHL(14)=KCHL(7)
KCHL(15)=KCHL(6)

IF (LHOOK) CALL DR_HOOK('HIRS_CLD',1,ZHOOK_HANDLE)

END SUBROUTINE HIRS_CLD

