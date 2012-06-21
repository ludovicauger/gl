      SUBROUTINE NMICOST(PVORDI,PDIVDI,PTDI,PSPDI)

!**** *NMICOST*  - NMI-JC contribution of the cost function in spectral space

!     Purpose.
!     --------
!     EVALUATE THE TERM :dG/dt:2  AND ITS GRADIENT.

!**   Interface.
!     ----------
!        *CALL* *NMICOST(....)

!        Explicit arguments :
!        --------------------
!        PVORDI - vorticity
!        PDIVDI - divergence
!        PTDI   - temperature
!        PSPDI  - surface pressure variable

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Jean-Noel Thepaut  *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-02-15
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!        Modified : 96-02-20 L.Isaksen   Adapted for Message Passing
!        Modified : 96-07-25 E.Andersson Fujitsu vectorisation
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVL   ,NF3D     ,NSMAX    ,NSPEC2   ,NUMP
      USE YOMDYN   , ONLY : NLOSP    ,SIPR     ,SITR
      USE YOMCOSJC , ONLY : FJCCOST  ,RINCLJC
      USE YOMCST   , ONLY : RD       ,RCPD
      USE YOMGEM   , ONLY : VAH      ,VDELB
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPSP
      USE YOMLAP   , ONLY : NASM0    ,MYMS     ,RLAPIN
      USE YOMVAR   , ONLY : ALPHAG
      USE YOMJG    , ONLY : NFGGRAV
      USE YOMMP    , ONLY : NPSP

      IMPLICIT LOGICAL(L)

      REAL PVORDI(NFLEVL,NSPEC2),PDIVDI(NFLEVL,NSPEC2),
     &     PTDI(NFLEVL,NSPEC2),PSPDI(NSPEC2)

      REAL ZSIPR(NFLEVL)
      REAL ZWK1(NFLEVL),ZWK2(NFLEVL),ZWK3(NFLEVL)

!    -------------------------------------------------------------

!*       1.    CONSTRAINT |dG/dt|2 IN JC.
!              --------------------------


!*       1.1   DEFINE CONSTANTS.
!              -----------------
      IGRAV0 = NFGGRAV
      IGRAV1 = NFGGRAV+1
      IGRAV2 = NFGGRAV+2

!*       1.2   COMPUTATION OF |dG/dt|2.
!              ------------------------

      DO JLEV=1,NFLEVL
        ZSIPR(JLEV)=VAH(JLEV)-VAH(JLEV-1) + SIPR*VDELB(JLEV)
      ENDDO

      IF(NLOSP.EQ.0) THEN
        ZSIC=SIPR
      ELSEIF(NLOSP.EQ.1) THEN
        ZSIC=1./SIPR
      ELSE
        ZSIC=0.
        PRINT *,' NMICOST -BAD NLOSP'
        CALL ABOR1('NMICOST - BAD NLOSP')
      ENDIF

! -----  VORTICITY, DIVERGENCE, TEMPERATURE, and SURFACE PRESSURE 

      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        ZMET=1.+REAL(MIN(1,IM))
        DO JIR=0,MIN(1,IM)
          DO JN=IM,NSMAX
            IF ((IM.EQ.0.AND.JN.LE.IGRAV0) .OR.
     &          (IM.EQ.1.AND.JN.LE.IGRAV1) .OR.
     &          (IM.EQ.2.AND.JN.LE.IGRAV2)) THEN
              ZCO=0.
            ELSE
              ZCO=1.
            ENDIF

            INM = NASM0(IM)+(JN-IM)*2+JIR
!OCL NOALIAS
            DO JLEV=1,NFLEVL
              ZFACT1=RLAPIN(JN)*ZSIPR(JLEV)/2.*ALPHAG*ZCO
              ZWK1(JLEV)=-ZMET*ZFACT1
     &                   *PVORDI(JLEV,INM)**2
              SPVOR(JLEV,INM) =SPVOR(JLEV,INM)-RINCLJC(1)
     &                         *ZFACT1*PVORDI(JLEV,INM)*2

              ZWK2(JLEV)=-ZMET*ZFACT1
     &                   *PDIVDI(JLEV,INM)**2
              SPDIV(JLEV,INM) =SPDIV(JLEV,INM)-RINCLJC(2)
     &                         *ZFACT1*PDIVDI(JLEV,INM)*2

              ZFACT2=RCPD*ZSIPR(JLEV)/SITR/2.*ALPHAG*ZCO
              ZWK3(JLEV)=ZMET*ZFACT2
     &                  *PTDI(JLEV,INM)**2
              SPT(JLEV,INM)   =SPT(JLEV,INM)+RINCLJC(3)
     &                         *ZFACT2*PTDI(JLEV,INM)*2
            ENDDO
            FJCCOST(1,JMLOC)=FJCCOST(1,JMLOC)+SUM(ZWK1(:))
            FJCCOST(2,JMLOC)=FJCCOST(2,JMLOC)+SUM(ZWK2(:))
            FJCCOST(3,JMLOC)=FJCCOST(3,JMLOC)+SUM(ZWK3(:))

            IF (NPSP.EQ.1) THEN
              ZFACT3=RD*SITR*ZSIC/2.*ALPHAG*ZCO
              FJCCOST(NF3D+1,JMLOC)=FJCCOST(NF3D+1,JMLOC)+
     &                              ZMET*ZFACT3*PSPDI(INM)**2
              SPSP(INM)  =SPSP(INM)+RINCLJC(NF3D+1)*ZFACT3*
     &                    PSPDI(INM)*2.
            ENDIF
          ENDDO
        ENDDO
      ENDDO


!    -------------------------------------------------------------

      RETURN
      END SUBROUTINE NMICOST
