      SUBROUTINE CPXFU(KIDIA,KFDIA,KSTC,KENDC,KPCT,KSTGLO,LDRESET,
     &    PXDICQ, PXDICS, PXDITQ, PXDITS,
     &    PXPLCL, PXPLCN, PXPLSL, PXPLSN,
     &    PXRSO,  PXRTH,  PCLCT,
     &    PXTRCU, PXTRCV, PXTRDU, PXTRDV, PXTRTU, PXTRTV,
     &    PXNEB,  PXTS,   PXTP,   PXWS,   PXWP,   PXSNS,
     &    PXUCLS, PXVCLS, PXTCLS, PXQCLS, PXRHCLS,
     &    PCLCH,  PCLCM,  PCLCL,  PCLCC,
     &    PXPHIFB,PXUB,   PXVB,   PXTB,   PXQB,
     &    PXFONTE,PXFCHSP,PXFLWSP,PXFEVL, PXRUISP,PXRUISS,
     &    PXFEVV, PXFTR,  PXRUISL)


      USE YOMDIM   , ONLY : NDGSA    ,NFLEVG   ,NPROMA
      USE YOMCT0   , ONLY : LIOXFU
      USE YOMIOS   , ONLY : NIOXFU   ,NPCKFXF  ,NEXPBXF
      USE YOMPHY   , ONLY : LNEIGE   ,LSOLV
      USE YOMXFU   , ONLY : NFDXFU   ,LXFU     ,LXTRD    ,LXTRC    ,
     &            LXTRT    ,LXPLC    ,LXPLS    ,LXR      ,LXNEB    ,
     &            LXNEBTT  ,LXNEBPA  ,LXSF     ,LXRES    ,LXCLS    ,
     &            LXBAS    ,LXSOIL   ,LTXTRD   ,LTXTRC   ,LTXTRT   ,
     &            LTXPLC   ,LTXPLS   ,LTXR     ,LTXNEB
      USE YOMSTA   , ONLY : STPRE
      USE YOMXFUB  , ONLY : NLENXFUB ,XFUBUF   ,NSTAXFUB
      USE PTRXFU   , ONLY : MXTRDU   ,MXTRDV   ,MXTRCU   ,MXTRCV   ,
     &            MXDICQ   ,MXDICS   ,MXTRTU   ,MXTRTV   ,MXDITQ   ,
     &            MXDITS   ,MXPLCL   ,MXPLSL   ,MXPLCN   ,MXPLSN   ,
     &            MXRSO    ,MXRTH    ,MXNEB    ,MXNEBT   ,MXTS     ,
     &            MXTP     ,MXWS     ,MXWP     ,MXSNS    ,MXUCLS   ,
     &            MXVCLS   ,MXTCLS   ,MXQCLS   ,MXRHCLS  ,MXPHIFB  ,
     &            MXUB     ,MXVB     ,MXTB     ,MXQB     ,MXTN     ,
     &            MXTX     ,MXNBCON  ,MXNBHAU  ,MXNBMOY  ,MXNBBAS  ,
     &            MXFONTE  ,MXFCHSP  ,MXFLWSP  ,MXFEVL   ,MXRUISP  ,
     &            MXRUISS  ,MXFEVV   ,MXFTR    ,MXRUISL

#ifdef DOC

!**** *CPXFU* - INTERFACE FOR INSTANTANEOUS FLUXES.

!     Purpose.
!     --------
!           DIAGNOSTICS OF PHYSICAL FLUXES.

!**   Interface.
!     ----------
!        *CALL* *CPXFU*

!        Explicit arguments :
!        --------------------

!       NPROMA                 - HORIZONTAL DIMENSION                 (INPUT)
!       KGL1,KGL2              - KGL1 TO KGL2 LATITUDES OF WORK.      (INPUT)
!       KSTABUF                - KSTABUF(JGL) FOR LATITUDE JGL        (INPUT)
!       FLUXES COMING FROM THE PHYSICAL PARAMETERIZATIONS             (INPUT)


!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        O. CLARY

!     Modifications.
!     --------------
!        Original : 06/92 D'APRES CUMCO
!        Modified : 18/08/93 R. El khatib (PBL temperature extrema)
!        Modified : 09/09/93 R. El khatib (Partial cloudiness)
!        Modified : 07/10/94 EB and DG (surface fluxes)
!        Modified : 13/03/97 JPh. Piedelievre (Distributed Memory)
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


      REAL PXDICQ(NPROMA,0:NFLEVG), PXDICS(NPROMA,0:NFLEVG)
      REAL PXDITQ(NPROMA,0:NFLEVG), PXDITS(NPROMA,0:NFLEVG)
      REAL PXPLCL(NPROMA,0:NFLEVG)
      REAL PXPLCN(NPROMA,0:NFLEVG), PXPLSL(NPROMA,0:NFLEVG)
      REAL PXPLSN(NPROMA,0:NFLEVG), PXRSO (NPROMA,0:NFLEVG)
      REAL PXRTH (NPROMA,0:NFLEVG), PXTRCU(NPROMA,0:NFLEVG)
      REAL PXTRCV(NPROMA,0:NFLEVG), PXTRDU(NPROMA,0:NFLEVG)
      REAL PXTRDV(NPROMA,0:NFLEVG), PXTRTU(NPROMA,0:NFLEVG)
      REAL PXTRTV(NPROMA,0:NFLEVG)
      REAL PXNEB (NPROMA,1:NFLEVG)
      REAL PXTS   (NPROMA), PXTP   (NPROMA), PXWS   (NPROMA)
      REAL PXWP   (NPROMA), PXSNS  (NPROMA), PXUCLS (NPROMA)
      REAL PXVCLS (NPROMA), PXTCLS (NPROMA), PXQCLS (NPROMA)
      REAL PXRHCLS(NPROMA), PXPHIFB(NPROMA), PXUB   (NPROMA)
      REAL PXVB   (NPROMA), PXTB   (NPROMA), PXQB   (NPROMA)
      REAL PCLCT(NPROMA), PCLCH(NPROMA), PCLCM(NPROMA)
      REAL PCLCL(NPROMA), PCLCC(NPROMA)
      REAL PXFONTE(NPROMA), PXFCHSP(NPROMA), PXFLWSP(NPROMA),
     & PXFEVL (NPROMA), PXRUISP(NPROMA), PXRUISS(NPROMA),
     & PXFEVV (NPROMA), PXFTR  (NPROMA), PXRUISL(NPROMA)


!     local array

      REAL ZXFU(NPROMA,NFDXFU)

!     Interface for using sc2rdg and sc2wrg

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1.    READ IN INST. FIELDS AND COMPUTE POINTERS.
!              ------------------------------------------


!*    1.1   READ IN FIELDS
      LLREAD=.NOT.LDRESET

      CALL SC2RDG(NPROMA,KPCT,NFDXFU,NIOXFU,NDGSA,
     &XFUBUF,NLENXFUB,NSTAXFUB(KPCT)+(KSTGLO-1)*NFDXFU,LIOXFU,
     &KSTC,KENDC,NPCKFXF,NEXPBXF,ZXFU)

!*    1.2   RESET EXTREME TEMPERATURES
      IF (LDRESET.AND.LXCLS) THEN
        DO JROF=KIDIA,KFDIA
          ZXFU(JROF,MXTN)=100000.
          ZXFU(JROF,MXTX)=0.
        ENDDO
      ENDIF

!     -----------------------------------------------------------------

!*       2.    COPY FLUXES.
!              ------------


      IF (LXFU) THEN
! LAST PRESSURE LAYER GREATER THAN 850 HPA, 550 HPA
        CALL SEAPRE(85000.,INF850,STPRE,NFLEVG)
        CALL SEAPRE(55000.,INF550,STPRE,NFLEVG)
! FULL LEVEL CLOSEST TO 850 HPA, 550 HPA
        INF850=INF850-1
        INF550=INF550-1
        IF (LXTRD) THEN
          IF (LTXTRD) THEN
            INFLEV=NFLEVG
          ELSE
            INFLEV=0
          ENDIF
!JPH BE CAREFUL! THAT ROUTINE CAN'T WORK FOR INFLEV=NFLEVG
!JPH BECAUSE ZXFU AND GXUBUF DIMENSIONS!!!!!!!!!!!!!!!!!!!
          DO JLEV=0,INFLEV
            IF (LTXTRD) THEN
              IJLEV=JLEV
            ELSE
              IJLEV=NFLEVG
            ENDIF
            DO JROF=KIDIA,KFDIA
              ZXFU(JROF,JLEV+MXTRDU)=PXTRDU(JROF,IJLEV)
              ZXFU(JROF,JLEV+MXTRDV)=PXTRDV(JROF,IJLEV)
            ENDDO
          ENDDO
        ENDIF
        IF (LXTRC) THEN
          IF (LTXTRC) THEN
            INFLEV=NFLEVG
          ELSE
            INFLEV=0
          ENDIF
          DO JLEV=0,INFLEV
            IF (LTXTRC) THEN
              IJLEV1=JLEV
              IJLEV2=JLEV
            ELSE
              IJLEV1=INF550
              IJLEV2=INF850
            ENDIF
            DO JROF=KIDIA,KFDIA
              ZXFU(JROF,JLEV+MXTRCU)=PXTRCU(JROF,IJLEV1)
              ZXFU(JROF,JLEV+MXTRCV)=PXTRCV(JROF,IJLEV1)
              ZXFU(JROF,JLEV+MXDICQ)=PXDICQ(JROF,IJLEV2)
              ZXFU(JROF,JLEV+MXDICS)=PXDICS(JROF,IJLEV2)
            ENDDO
          ENDDO
        ENDIF
        IF (LXTRT) THEN
          IF (LTXTRT) THEN
            INFLEV=NFLEVG
          ELSE
            INFLEV=0
          ENDIF
          DO JLEV=0,INFLEV
            IF (LTXTRT) THEN
              IJLEV=JLEV
            ELSE
              IJLEV=NFLEVG
            ENDIF
            DO JROF=KIDIA,KFDIA
              ZXFU(JROF,JLEV+MXTRTU)=PXTRTU(JROF,IJLEV)
              ZXFU(JROF,JLEV+MXTRTV)=PXTRTV(JROF,IJLEV)
              ZXFU(JROF,JLEV+MXDITQ)=PXDITQ(JROF,IJLEV)
              ZXFU(JROF,JLEV+MXDITS)=PXDITS(JROF,IJLEV)
            ENDDO
          ENDDO
        ENDIF
        IF (LXPLC) THEN
          IF (LTXPLC) THEN
            INFLEV=NFLEVG
          ELSE
            INFLEV=0
          ENDIF
          DO JLEV=0,INFLEV
            IF (LTXPLC) THEN
              IJLEV=JLEV
            ELSE
              IJLEV=NFLEVG
            ENDIF
            DO JROF=KIDIA,KFDIA
              ZXFU(JROF,JLEV+MXPLCL)=PXPLCL(JROF,IJLEV)
              IF (LNEIGE) THEN
                ZXFU(JROF,JLEV+MXPLCN)=PXPLCN(JROF,IJLEV)
              ENDIF
            ENDDO
          ENDDO
        ENDIF
        IF (LXPLS) THEN
          IF (LTXPLS) THEN
            INFLEV=NFLEVG
          ELSE
            INFLEV=0
          ENDIF
          DO JLEV=0,INFLEV
            IF (LTXPLS) THEN
              IJLEV=JLEV
            ELSE
              IJLEV=NFLEVG
            ENDIF
            DO JROF=KIDIA,KFDIA
              ZXFU(JROF,JLEV+MXPLSL)=PXPLSL(JROF,IJLEV)
              IF (LNEIGE) THEN
                ZXFU(JROF,JLEV+MXPLSN)=PXPLSN(JROF,IJLEV)
              ENDIF
            ENDDO
          ENDDO
        ENDIF
        IF (LXR) THEN
          IF (LTXR) THEN
            INFLEV=NFLEVG
          ELSE
            INFLEV=1
          ENDIF
          DO JLEV=0,INFLEV
            IF (LTXR) THEN
              IJLEV=JLEV
            ELSE
              IJLEV=NFLEVG*JLEV
            ENDIF
            DO JROF=KIDIA,KFDIA
              ZXFU(JROF,JLEV+MXRSO)=PXRSO(JROF,IJLEV)
              ZXFU(JROF,JLEV+MXRTH)=PXRTH(JROF,IJLEV)
            ENDDO
          ENDDO
        ENDIF
        IF (LXNEB) THEN
          IF (LTXNEB) THEN
            INFLEV=NFLEVG
          ELSE
            INFLEV=1
          ENDIF
          DO JLEV=1,INFLEV
            IF (LTXNEB) THEN
              IJLEV=JLEV
            ELSE
              IJLEV=INF550
            ENDIF
            DO JROF=KIDIA,KFDIA
              ZXFU(JROF,JLEV+MXNEB-1)=PXNEB(JROF,IJLEV)
            ENDDO
          ENDDO
        ENDIF
        IF (LXNEBTT) THEN
          DO JROF=KIDIA,KFDIA
            ZXFU(JROF,MXNEBT)=PCLCT(JROF)
          ENDDO
        ENDIF
        IF (LXSF ) THEN
          DO JROF=KIDIA,KFDIA
            ZXFU(JROF,MXTS)=PXTS(JROF)
            ZXFU(JROF,MXTP)=PXTP(JROF)
          ENDDO
        ENDIF
        IF (LXRES) THEN
          DO JROF=KIDIA,KFDIA
            ZXFU(JROF,MXWS) =PXWS(JROF)
            ZXFU(JROF,MXWP) =PXWP(JROF)
            ZXFU(JROF,MXSNS)=PXSNS(JROF)
          ENDDO
        ENDIF
        IF (LXCLS) THEN
          DO JROF=KIDIA,KFDIA
            ZXFU(JROF,MXUCLS) =PXUCLS(JROF)
            ZXFU(JROF,MXVCLS) =PXVCLS(JROF)
            ZXFU(JROF,MXTCLS) =PXTCLS(JROF)
            ZXFU(JROF,MXQCLS) =PXQCLS(JROF)
            ZXFU(JROF,MXRHCLS)=MAX(0.,MIN(1.,PXRHCLS(JROF)))
            ZXFU(JROF,MXTN)   =MIN(ZXFU(JROF,MXTN),PXTCLS(JROF))
            ZXFU(JROF,MXTX)   =MAX(ZXFU(JROF,MXTX),PXTCLS(JROF))
          ENDDO
        ENDIF
        IF (LXBAS) THEN
          DO JROF=KIDIA,KFDIA
            ZXFU(JROF,MXPHIFB)=PXPHIFB(JROF)
            ZXFU(JROF,MXUB   )=PXUB(JROF)
            ZXFU(JROF,MXVB   )=PXVB(JROF)
            ZXFU(JROF,MXTB   )=PXTB(JROF)
            ZXFU(JROF,MXQB   )=PXQB(JROF)
          ENDDO
        ENDIF
        IF (LXNEBPA) THEN
          DO JROF=KIDIA,KFDIA
            ZXFU(JROF,MXNBCON)=PCLCC(JROF)
            ZXFU(JROF,MXNBHAU)=PCLCH(JROF)
            ZXFU(JROF,MXNBMOY)=PCLCM(JROF)
            ZXFU(JROF,MXNBBAS)=PCLCL(JROF)
          ENDDO
        ENDIF
        IF (LXSOIL) THEN
          DO JROF=KIDIA,KFDIA
            ZXFU(JROF,MXFONTE)=PXFONTE(JROF)
            ZXFU(JROF,MXFCHSP)=PXFCHSP(JROF)
            ZXFU(JROF,MXFLWSP)=PXFLWSP(JROF)
            ZXFU(JROF,MXFEVL )=PXFEVL(JROF)
            ZXFU(JROF,MXRUISP)=PXRUISP(JROF)
            ZXFU(JROF,MXRUISS)=PXRUISS(JROF)
          ENDDO
        ENDIF
        IF (LXSOIL.AND.LSOLV) THEN
          DO JROF=KIDIA,KFDIA
            ZXFU(JROF,MXFEVV )=PXFEVV(JROF)
            ZXFU(JROF,MXFTR  )=PXFTR(JROF)
            ZXFU(JROF,MXRUISL)=PXRUISL(JROF)
          ENDDO
        ENDIF
      ENDIF

!     -----------------------------------------------------------------

!*       3.    WRITE OUT INST. FIELDS .
!              -----------------------


!*    3.1   WRITE OUT FIELDS

      CALL SC2WRG(NPROMA,KPCT,NFDXFU,NIOXFU,NDGSA,
     &XFUBUF,NLENXFUB,NSTAXFUB(KPCT)+(KSTGLO-1)*NFDXFU,LIOXFU,
     &KSTC,KENDC,NPCKFXF,NEXPBXF,ZXFU)

!     -----------------------------------------------------------------

      RETURN
      END SUBROUTINE CPXFU
