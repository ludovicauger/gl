SUBROUTINE COUPLO4_COR_TEST(CDNAME,PLOCAL,KERROR)

!***** CUOPL04_COR_TES 

!**   PURPOSE.
!     --------
!      This routine checks coordinate fields received from the coupled model by
!      calculating the difference to the IFS grid 

!**   INTERFACE.
!     ----------
!              *COUPLEO4_COR_TEST (CDNAME,PLOCAL,KERROR) !

!      Explicit arguments :
!      --------------------
!               C_NAME      ... name of transient 
!                   OASIS4 User guide
!     AUTHOR.
!     -------
!     2006-28-06  J. Flemming

!     MODIFICATIONS.
!     --------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMGEM   , ONLY : NGPTOTG, NGPTOT
USE YOMLUN   , ONLY : NULERR
USE YOMDIM   , ONLY : NFLEVG  
USE YOMGC    , ONLY : GELAM  ,GELAT      

IMPLICIT NONE

CHARACTER (LEN=128), INTENT(IN)       :: CDNAME
REAL(KIND=JPRB),INTENT(IN)     :: PLOCAL(:,:) 
INTEGER(KIND=JPIM),INTENT(OUT) :: KERROR

REAL(KIND=JPRB)  :: ZPI  
REAL(KIND=JPRB)  :: ZTEST

INTEGER(KIND=JPIM) :: JLEV, JK
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('COUPLO4_COR_TEST',0,ZHOOK_HANDLE)
  
KERROR=0 

SELECT CASE (CDNAME) 

CASE ('ifs_lat')
  DO JLEV = 1,NFLEVG
    DO JK=1,NGPTOT
      ZTEST = (360.0_JPRB/(2.0_JPRB*ZPI))*GELAT(JK)-PLOCAL(JK,JLEV)
      IF (ABS(ZTEST) > 0.5) THEN 
        WRITE (NULERR,'(a,i6,5f9.3)') 'ERROR in LAT >0.5 at ',& 
         & JK, ZTEST,  PLOCAL(JK,JLEV), PLOCAL(JK,JLEV),& 
         & (360.0_JPRB/(2.0_JPRB*ZPI))*GELAM(JK),  & 
         & (360.0_JPRB/(2.0_JPRB*ZPI))*GELAT(JK)
        KERROR=KERROR+1
      ENDIF
    ENDDO
  ENDDO

CASE ('ifs_slon')
  DO JLEV = 1,NFLEVG
    DO JK=1,NGPTOT
      ZTEST =  SIN(GELAM(JK)) - PLOCAL(JK,JLEV) 
      IF (ABS(ZTEST) > 0.005) THEN 
        WRITE (NULERR,'(a,i6,5f9.3)') 'ERROR in SLON >0.5 at',& 
         & JK, ZTEST,  PLOCAL(JK,JLEV), PLOCAL(JK,JLEV),& 
         & (360.0_JPRB/(2.0_JPRB*ZPI))*GELAM(JK),  & 
         & (360.0_JPRB/(2.0_JPRB*ZPI))*GELAT(JK)
        KERROR=KERROR+1
      ENDIF
    ENDDO
  ENDDO
  
CASE ('ifs_lev')
  DO JLEV = 1,NFLEVG
    DO JK=1,NGPTOT
      ZTEST =  ABS(PLOCAL(JK,JLEV)-float(JLEV))  
      IF (ZTEST > 0.0) THEN
        WRITE (NULERR,'(a,2i6,5f9.3)') 'ERROR in VERT >0.5 at', & 
         & JK,JLEV, PLOCAL(JK,JLEV), float(JLEV)
        KERROR=KERROR+1    
      ENDIF
    ENDDO
  ENDDO
  
END SELECT

IF (LHOOK) CALL DR_HOOK('COUPLO4_COR_TEST',1,ZHOOK_HANDLE)

END SUBROUTINE COUPLO4_COR_TEST

