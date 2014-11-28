!     #########################
      SUBROUTINE AVERAGE2_OROGRAPHY(L_SHAD)
!     #########################
!
!!**** *AVERAGE2_OROGRAPHY* computes the cover fractions
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!   
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!
!!    V. Masson         Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original    10/12/97
!!    C.Wastl        09/14
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE MODD_PGDWORK,       ONLY : NSIZE, XSUMVAL, XSUMVAL2, LSSQO, XSSQO, NSSO, &
                               XSUMVAL4, XSUMVAL5, FILEN_SHA, NSIZE2, NSIZE3, & !orographic shadowing
                               NSIZE4, SHA_NR, MAXRSH, MINRSH 
USE MODD_SURF_ATM_SSO_n, ONLY : XAVG_ZS, XSSO_STDEV, XSIL_ZS, &
                                NFRAC_SHA, XAVG_SLO, FRASP, RSLOPE, XAVG_SVF, & !orographic shadowing
                                XSHA, XSHB
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
USE MODD_CSTS ,ONLY : XPI
USE MODI_GET_LUOUT
!
IMPLICIT NONE
!
!*    0.1    Declaration of arguments
!            ------------------------
LOGICAL, INTENT(IN)      :: L_SHAD !switch for orographic shadowing
!
!
!*    0.2    Declaration of other local variables
!            ------------------------------------
!
INTEGER                  :: JL
REAL,    DIMENSION(NSSO) :: ZMAXX
REAL,    DIMENSION(NSSO) :: ZMAXY
LOGICAL, DIMENSION(NSSO) :: GSEGX
LOGICAL, DIMENSION(NSSO) :: GSEGY
REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER                  :: JFRAC, RSHEND, RSHL !loop index for orographic shadowing
INTEGER                  :: ILUOUT

IF (LHOOK) CALL DR_HOOK('AVERAGE2_OROGRAPHY',0,ZHOOK_HANDLE)

CALL GET_LUOUT('LFI   ',ILUOUT)
IF(L_SHAD==.FALSE.)THEN
!
!----------------------------------------------------------------------------
!
!*    1.     Mean orography
!            --------------
!
IF (LHOOK) CALL DR_HOOK('AVERAGE2_OROGRAPHY',0,ZHOOK_HANDLE)
WHERE (NSIZE(:)/=0)
  XAVG_ZS(:)=XSUMVAL(:)/NSIZE(:)
END WHERE
!
!-------------------------------------------------------------------------------
!
!*    2.     Standard deviation
!            ------------------
!
WHERE (NSIZE(:)/=0)
  XSSO_STDEV(:)=SQRT( MAX(0.,XSUMVAL2(:)/NSIZE(:) - XAVG_ZS(:)*XAVG_ZS(:)) )
END WHERE
!
!-------------------------------------------------------------------------------
!
!*    3.     Silhouette orography
!            --------------------
!
DO JL=1,SIZE(XSIL_ZS)
  IF (NSIZE(JL)==0) CYCLE
  ZMAXX(:) = MAXVAL(XSSQO(:,:,JL),DIM=2)
  GSEGX(:) = ANY   (LSSQO(:,:,JL),DIM=2)
  ZMAXY(:) = MAXVAL(XSSQO(:,:,JL),DIM=1)
  GSEGY(:) = ANY   (LSSQO(:,:,JL),DIM=1)
  XSIL_ZS(JL) =0.5*(  SUM(ZMAXX(:),MASK=GSEGX(:)) / COUNT(GSEGX(:)) &
                      + SUM(ZMAXY(:),MASK=GSEGY(:)) / COUNT(GSEGY(:)) )  
  
END DO

ELSE IF(L_SHAD==.TRUE.)THEN
!
!----------------------------------------------------------------------------
!
!*    4.     Orographic shadowing
!            --------------
!
  IF (FILEN_SHA=='YSLO')THEN
    WHERE (NSIZE2(:)/=0)
       XAVG_SLO(:)=XSUMVAL4(:)/NSIZE2(:)
    END WHERE

  ELSE IF (FILEN_SHA=='YASP')THEN
    DO JFRAC=1,NFRAC_SHA
      WHERE (NSIZE2(:)/=0)
         FRASP(:,JFRAC)=float(NSIZE3(:,JFRAC))/float(NSIZE2(:))
      END WHERE
      WHERE (NSIZE4(:,JFRAC)/=0)
         RSLOPE(:,JFRAC)=XSUMVAL5(:,JFRAC)/NSIZE4(:,JFRAC)
      END WHERE
    END DO

  ELSE IF (FILEN_SHA=='YSVF')THEN
    WHERE (NSIZE2(:)/=0)
       XAVG_SVF(:)=XSUMVAL4(:)/NSIZE2(:)
    END WHERE  

  ELSE IF (FILEN_SHA=='YLHA')THEN
    MAXRSH(:)=MAXRSH(:)*XPI/180.
    MINRSH(:)=MINRSH(:)*XPI/180.
    RSHEND=SIZE(MAXRSH)
    DO RSHL=1,RSHEND
       IF((NSIZE2(RSHL)==0).OR.(MAXRSH(RSHL)<=0.01))THEN
       XSHA(RSHL,SHA_NR)=1.
       XSHB(RSHL,SHA_NR)=1.
       ELSE
          IF((MAXRSH(RSHL)-MINRSH(RSHL))<=0.01)THEN
            MINRSH(RSHL)=MAXRSH(RSHL)-0.01
            XSHA(RSHL,SHA_NR)=1./(SIN(MAXRSH(RSHL))-SIN(MINRSH(RSHL)))
            XSHB(RSHL,SHA_NR)=-XSHA(RSHL,SHA_NR)*SIN(MINRSH(RSHL))
          ELSE
            XSHA(RSHL,SHA_NR)=(1.-1./FLOAT(NSIZE2(RSHL)))/(SIN(MAXRSH(RSHL))-SIN(MINRSH(RSHL)))
            XSHB(RSHL,SHA_NR)=-XSHA(RSHL,SHA_NR)*SIN(MINRSH(RSHL))
          END IF
       END IF
    END DO
    WHERE(XSHB(:,SHA_NR)<-1.0)XSHB(:,SHA_NR)=-1.0
    WHERE(XSHB(:,SHA_NR)>1.0)XSHB(:,SHA_NR)=1.0
  END IF

END IF
!
IF (LHOOK) CALL DR_HOOK('AVERAGE2_OROGRAPHY',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE AVERAGE2_OROGRAPHY
