      SUBROUTINE EGEO923

      USE YOMLUN   , ONLY : NULOUT
      USE YOMCLI   , ONLY : LGLOBE   ,NDATX    ,NDATY    ,NGLOBX   ,
     &            ELONSW   ,ELATSW   ,ELONNE   ,ELATNE   ,EDLON    ,
     &            EDLAT
      USE YEMCLI   , ONLY : NILCLI1  ,NILCLI2  ,NJLCLI1  ,NJLCLI2
      USE YOMDIL   , ONLY : NPOTYP   ,SLAPO    ,GLAPO    ,SLOPO    ,
     &            GLOPO    ,FACDI
      USE YOMGEM   , ONLY : NSTTYP   ,RMUCEN   ,RLOCEN   ,RSTRET
 
#ifdef DOC
!**** *EGEO923*
 
!     PURPOSE.
!     --------
!      Initialize YEMCLI and YOMDIL in configuration 923 (ALADIN).
 
!     INTERFACE.
!     ----------
!      CALL EGEO923
 
!     AUTHORS.
!     --------
!      D. Giard 97-11-04 from INCLI0 (Luc Gerard) and GEO923
 
!     MODIFICATIONS.
!     --------------
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

!     1. YEMCLI

! Set default values.
      NILCLI1= 1
      NILCLI2= NDATX
      NJLCLI1= 1
      NJLCLI2= NDATY

!  Compute and check corners coordinates in global grid.
      IF (.NOT.LGLOBE) THEN
        IJ1= NINT((90.+ELATSW)/EDLAT+0.5)
        IJ2= NINT((90.+ELATNE)/EDLAT-0.5)
        II1= NINT((180.*(1.-SIGN(1.,ELONSW))+ELONSW)/EDLON+0.5)
        II2= NINT((180.*(1.-SIGN(1.,ELONNE))+ELONNE)/EDLON-0.5)

        IF ((IJ2-IJ1+1).NE.NDATY) THEN
          WRITE(UNIT=NULOUT,FMT=
     &    '(''NO AGREEMENT BETWEEN ELATSW, ELATNE AND NDATY'')')
          CALL ABOR1
        ENDIF
        IF ((II2-II1+1.NE.NDATX).AND.(II2-II1+1+NGLOBX.NE.NDATX)) THEN
          WRITE(UNIT=NULOUT,FMT=
     &    '(''NO AGREEMENT BETWEEN ELONSW, ELONNE AND NDATX'')')
          CALL ABOR1
        ENDIF
  
        NILCLI1=II1
        NILCLI2=II2
        NJLCLI1=IJ1
        NJLCLI2=IJ2
      ENDIF

! Print.

      WRITE(UNIT=NULOUT,FMT='(
     &  '' NILCLI1='',I5,'' NILCLI2='',I5,
     &  '' NJLCLI1='',I5,'' NJLCLI2='',I5)')
     &  NILCLI1,NILCLI2,NJLCLI1,NJLCLI2

!     2. YOMDIL (used in part 1 of E923, by ERELSPE,...)

      SLAPO = RMUCEN
      GLAPO = SQRT(1.-RMUCEN**2)
      SLOPO = SIN(RLOCEN)
      GLOPO = COS(RLOCEN)
      FACDI = RSTRET
      NPOTYP= NSTTYP

      RETURN
      END SUBROUTINE EGEO923
