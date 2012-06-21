      SUBROUTINE PMOP(PREF,POROG,PSOL,TPP,PTF)


       
!      *PMOP*  - Simple post processing operator
!                used in the Local Predictability Model.

!     Purpose.
!     --------
!           Post processing operator for local predictability model.

!     Interface.
!     ----------
!        *CALL* *PMOP(PREF,POROG,PSOL,TPP,PTF)*

!        Explicit arguments :   PREF         : Standard pressure level   (input)
!        --------------------   POROG        : Surface geopotentiel      (input)
!                               PSOL         : Surface pressure          (input)
!                               PTF(0:NFLEVG) : Temperature on full level (input)
!                               PTT          : Post process temperature  (output

!        Implicit arguments :
!        --------------------
!        PARDIM
!        YOMDIM
!        YOMGEM

!     Method.
!     -------
!        See documentation

!     Externals.         GPPREH  : Compute half level pressure
!     ----------         GPXYB   :
!                        GPPREF  : Compute full level pressure
!                        PPINIT  :
!                        CTSTAR  :
!                        PPT     : Post process temperature


!     Reference.
!     ----------
!        None

!     Author.
!     -------
!        Yves Bouteloup  *Meteo-France*

!     Modifications.
!     --------------
!        Original : 94-09-30
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG   ,NPPM     
      USE YOMSTA   , ONLY : NLEXTRAP
      USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB
      
      IMPLICIT LOGICAL(L)


      LOGICAL LLBELO,LLBELS,LLBLES,LLBLOW

      REAL ZPRESH(0:NFLEVG),ZPRESF(NFLEVG)
      REAL ZDELP(NFLEVG),ZRDELP(NFLEVG),ZLNPR(NFLEVG),ZALPH(NFLEVG)
      REAL ZRTGR(NFLEVG),ZRPRES(NFLEVG),ZRPP(NFLEVG)
      REAL ZRXP(0:NFLEVG,NPPM),ZRXPD(0:NFLEVG,NPPM)
      REAL PTF(0:NFLEVG)

      INTEGER ILEVB(NPPM)

      ZPRESH(NFLEVG)=PSOL
      
      
      CALL GPPREH(1,1,1,NFLEVG,VAH,VBH,ZPRESH)

      CALL GPXYB(1,1,1,NFLEVG,VDELB,VC
     &    ,ZPRESH,ZDELP,ZRDELP,ZLNPR,ZALPH,ZRTGR
     &    ,ZRPRES,ZRPP)

      CALL GPPREF(1,1,1,NFLEVG,VAH,VBH
     &                 ,ZALPH,ZPRESH,ZPRESF)

      CALL PPINIT(1,1,1,NFLEVG,ZPRESH,ZPRESF,
     &                  ZRXP,ZRXPD)

      CALL CTSTAR(1,1,1,PTF(NLEXTRAP),ZPRESH(NFLEVG),ZPRESF(NLEXTRAP)
     &           ,POROG,ZTSURF,ZT0)


!       On cherche le niveau immediatement dessous

      ILEV=0
 200  ILEV=ILEV+1
      IF (ILEV.GT.NFLEVG) GOTO 300
      IF (ZPRESF(ILEV).LT.PREF) GOTO 200
 300  CONTINUE 
      DO INPP=1,NPPM
        ILEVB(INPP)=ILEV
      ENDDO
      IF (ILEV.LE.NFLEVG) THEN
        LLBELO=.FALSE.
        LLBELS=.FALSE.
        LLBLES=.FALSE.
        LLBLOW=.FALSE.
        LLEXTR=.FALSE.
      ELSE
        LLBELO=.TRUE.
        LLBLOW=.TRUE.
        IF (PREF.GT.PSOL) THEN
          LLBELS=.TRUE.
          LLBLES=.TRUE.
        ELSE
          LLBELS=.FALSE.
          LLBLES=.FALSE.
        ENDIF
        LLEXTR=.TRUE.
      ENDIF                  
      CALL PPT(1,1,1,NFLEVG,1,1,ILEVB,
     &               PREF,POROG,LLBELO,LLBELS,LLBLOW,LLBLES,LLEXTR,
     &               ZRXP,ZRXPD,ZTSURF,ZT0,
     &               PTF,TPP)


      RETURN
      END SUBROUTINE PMOP

