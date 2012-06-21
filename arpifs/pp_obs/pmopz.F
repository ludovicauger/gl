      SUBROUTINE PMOPZ(PREF,POROG,PSOL,PTZ,PTF,PQ)

!      *PMOPZ*  - Simple post processing operator (for geopot)
!                used in the Local Predictability Model.

!     Purpose.
!     --------
!           Post processing operator for local predictability model.

!     Interface.
!     ----------
!        *CALL* *PMOPZ(PREF,POROG,PSOL,PTT,PTZ,PTF)*

!        Explicit arguments :   PREF         : Standard pressure level        (input)
!        --------------------   PSOL         : Surface pressure               (input)
!                               POROG        : Surface geopotentiel           (input)
!                               PTZ          : Post process geopotentiel      (output)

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
!                        PPQ     : Post process exotic variable (like std dev !)


!     Reference.
!     ----------
!        None

!     Author.
!     -------
!        Yves Bouteloup  *Meteo-France*

!     Modifications.
!     --------------
!        Original : 94-09-30   (PMOP !)
!        Yves Bouteloup : 95-12-25 (compute geopotentiel)
!        L. Isaksen : 96-02-20  NFLEV --> NFLEVG
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG   ,NPPM
      USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB

      IMPLICIT LOGICAL(L)


      LOGICAL LLBELO,LLBLOW

      REAL ZPRESH(0:NFLEVG),ZPRESF(NFLEVG)
      REAL ZDELP(NFLEVG),ZRDELP(NFLEVG),ZLNPR(NFLEVG),ZALPH(NFLEVG)
      REAL ZRTGR(NFLEVG),ZRPRES(NFLEVG),ZRPP(NFLEVG)
      REAL ZRXP(0:NFLEVG,NPPM),ZRXPD(0:NFLEVG,NPPM)
      REAL PTF(0:NFLEVG)
      REAL PQ(NFLEVG),ZQI(NFLEVG),ZQL(NFLEVG),ZCP(NFLEVG)
      REAL ZR0(NFLEVG),ZKAPA(NFLEVG)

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



!       Search model level under standard level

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
        LLBLOW=.FALSE.
      ELSE
        LLBELO=.TRUE.
        LLBLOW=.TRUE.
      ENDIF                  
      LLBELS=.FALSE.
      LLBLES=.FALSE.
      LLDXTR=.FALSE.
      ZTSTAR=PTF(NFLEVG)
      ZT0=288.
      ZLNPRES=LOG(PREF)
      WRITE(0,*) 'Tempe sol : ',ZTSTAR
      WRITE(0,*) 'Orog      : ',POROG
      WRITE(0,*) 'Psol      : ',PSOL


      DO JLEV=1,NFLEVG
        ZQL(JLEV)=0.
        ZQI(JLEV)=0.
      ENDDO   
      CALL GPRCP(1,1,1,NFLEVG,PQ,ZQI,ZQL,ZCP,ZR0,ZKAPA)

      CALL PPGEOP(1,1,1,NFLEVG,1,1,ILEVB,
     &                  PREF,ZLNPRES,LLBELO,LLBELS,LLBLOW,LLBLES,
     &                  LLDXTR,POROG,ZRXP,ZRXPD,ZTSTAR,ZT0,ZR0,ZLNPR
     &                 ,ZALPH,PTF,PTZ)  

      RETURN
      END SUBROUTINE PMOPZ

