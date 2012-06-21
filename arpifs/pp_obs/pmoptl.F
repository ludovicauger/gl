      SUBROUTINE PMOPTL(PREF,POROG,PSOL,TPP,PTF,PSOL5,PTF5)

!      *PMOPTL*  - Simple post processing operator
!                  use in the Local Predictability Model. (Tangent linear)

!     Purpose.
!     --------
!           Post processing operator for local predictability model.
!                       (Tangent linear)

!     Interface.
!     ----------
!        *CALL* *PMOPTL(PREF,POROG,PSOL,TPP,PTF,PSOL5,PTF5)*

!        Explicit arguments :   PREF         : Standard pressure level   (input)
!        --------------------   POROG        : Surface geopotentiel      (input)
!                               PSOL         : Surface pressure          (input)
!                               PTF(0:NFLEVG) : Temperature on full level (input)
!                               PTT          : Post process temperature  (output
!                               PSOL5        : Surface pressure (Trajec) (input
!                               PTF5(0:NFLEVG): Temperature on full level (input

!        Implicit arguments :
!        --------------------
!        PARDIM
!        YOMDIM
!        YOMGEM

!     Method.
!     -------
!        1 ---------> Compute trajectory (like PMOP)
!        2 ---------> Tangent linear post processing

!     Externals.         GPPREH  : Compute half level pressure
!     ----------         GPXYB   :
!                        GPPREF  : Compute full level pressure
!                        PPINIT  :
!                        CTSTAR  :
!                        GPPREHTL
!                        GPXYBTL
!                        GPPREFTL
!                        PPINITTL
!                        CTSTARTL
!                        PPTTL


!     Reference.
!     ----------
!        None

!     Author.
!     -------
!        Yves Bouteloup  *Meteo-France*

!     Modifications.
!     --------------
!        Original   : 94-09-30
!        L. Isaksen : 96-02-20  NFLEV --> NFLEVG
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
      REAL ZPRESH5(0:NFLEVG),ZPRESF5(NFLEVG),ZALPH5(NFLEVG)
      REAL ZDELP5(NFLEVG),ZRDELP5(NFLEVG),ZLNPR5(NFLEVG)
      REAL ZRTGR5(NFLEVG),ZRPRES5(NFLEVG),ZRPP5(NFLEVG)
      REAL ZRXP5(0:NFLEVG,NPPM),ZRXPD5(0:NFLEVG,NPPM)
      REAL PTF5(0:NFLEVG)

      INTEGER ILEVB(NPPM)

!        On commence par construire la trajectoire

      ZPRESH5(NFLEVG)=PSOL5
      CALL GPPREH(1,1,1,NFLEVG,VAH,VBH,ZPRESH5)
      CALL GPXYB(1,1,1,NFLEVG,VDELB,VC
     &    ,ZPRESH5,ZDELP5,ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5
     &    ,ZRPRES5,ZRPP5)
      CALL GPPREF(1,1,1,NFLEVG,VAH,VBH
     &                 ,ZALPH5,ZPRESH5,ZPRESF5)
      CALL PPINIT(1,1,1,NFLEVG,ZPRESH5,ZPRESF5,
     &                  ZRXP5,ZRXPD5)
      CALL CTSTAR(1,1,1,PTF5(NLEXTRAP),ZPRESH5(NFLEVG),ZPRESF5(NLEXTRAP)
     &           ,POROG,ZTSURF5,ZT05)

!       Puis lineaire tangent

      ZPRESH(NFLEVG)=PSOL
      CALL GPPREHTL(1,1,1,NFLEVG,VAH,VBH,ZPRESH)

      CALL GPXYBTL(1,1,1,NFLEVG,VDELB,VC
     &    ,ZPRESH,ZDELP,ZRDELP,ZLNPR,ZALPH,ZRTGR
     &    ,ZRPRES,ZRPP
     &    ,ZPRESH5,ZDELP5,ZRDELP5,ZLNPR5,ZRPRES5,ZRPP5)

      CALL GPPREFTL(1,1,1,NFLEVG,VAH,VBH
     &                 ,ZALPH,ZPRESH,ZPRESF
     &                 ,ZALPH5,ZPRESH5,ZPRESF5)

      CALL PPINITTL(1,1,1,NFLEVG,ZPRESH,ZPRESF,
     &                  ZRXP,ZRXPD
     &              ,ZPRESH5,ZPRESF5,ZRXP5)

      CALL CTSTARTL(1,1,1,PTF(NLEXTRAP),ZPRESH(NFLEVG),ZPRESF(NLEXTRAP)
     &           ,POROG,ZTSURF,ZT0
     &           ,PTF5(NLEXTRAP),ZPRESH5(NFLEVG),ZPRESF5(NLEXTRAP))


!       On cherche le niveau immediatement dessous

      ILEV=0
 200  ILEV=ILEV+1
      IF (ZPRESF5(ILEV).LT.PREF) GOTO 200
      DO INPP=1,NPPM
        ILEVB(INPP)=ILEV
      ENDDO
      LLBELO=.FALSE.
      LLBELS=.FALSE.
      LLBLOW=.FALSE.
      LLBLES=.FALSE.
      LLEXTR=.FALSE.
      CALL PPTTL(1,1,1,NFLEVG,1,1,ILEVB,
     &               PREF,POROG,LLBELO,LLBELS,LLBLOW,LLBLES,LLEXTR,
     &               ZRXP,ZRXPD,ZTSURF,ZT0,
     &               PTF,TPP,
     &               ZRXP5,ZRXPD5,ZTSURF5,ZT05,PTF5)


      RETURN
      END SUBROUTINE PMOPTL







