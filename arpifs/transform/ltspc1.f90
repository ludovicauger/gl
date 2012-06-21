      SUBROUTINE LTSPC1(CDCONF,KM,PEPSNM,PIA)


      USE YOMDIM   , ONLY : NFLEVL   ,NFTHER   ,NFPASS   ,NTMAX    ,
     &            NLEI1    ,NLEI2    ,LGRAQ    ,LADER
      USE YOMVPOS  , ONLY : NLEVUMOM ,LFIT3
      USE YOMMP    , ONLY : NPSP

#ifdef DOC

!**** *LTSPC1* - Compute U,V and N-S derivatives in spectral space

!     Purpose.
!     --------
!        In Laplace space compute the the winds
!        from vorticity and divergence.Also compute derivatives
!        of thermodynamic, passiv scalar varaibles and surface
!        pressure.

!**   Interface.
!     ----------
!        *CALL* *LTSPC1(CDCONF,KM,PEPSNM,PIA)*

!        Explicit arguments :  CDCONF - configuration of work
!        --------------------  KM - zonal wavenumber
!                              PEPSNM - REPSNM for wavenumber KM
!                              PIA(NLEI1,NLEI2) - spectral fields

!        Organisation within NLEI1:
!        NLEI1 = NSMAX+4+mod(NSMAX+4+1,2)
!                        overdimensioning
!        1        : n=NSMAX+2
!        2        : n=NSMAX+1
!        3        : n=NSMAX
!        .        :
!        .        :
!        NSMAX+3  : n=0
!        NSMAX+4  : n=-1

!        Organisation within NLEI2:
!        NLEI2=2*NFLEVL+2*NFLEVL+2*NFLEVL+2*NFLEVL+2+2*NFLEVL*NFPASS+2*NFLEVL*NFTHER+
!                vor      div       u        v    ps     p.s.v       thermodynamic

!                                              2+2*NFLEVL*NFPASS+2*NFLEVL*NFTHER
!                           derivatives/theta: ps    p.s.v      thermodynamic

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   VDTUV - vorticity,divergence to u and v
!     ----------   SPNSDE- derivatives/theta

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Temperton, 1991, MWR 119 p1303

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-07-01
!        Modified : 94-04-06 R. El Khatib Full-POS implementation
!        MPP Group: 95-10-01 Support for Distributed Memory version
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      CHARACTER*1 CDCONF
      REAL PEPSNM(0:NTMAX+2)
      REAL PIA(NLEI1,NLEI2)


!     ------------------------------------------------------------------

!*       1.    COMPUTE U V AND N-S DERIVATIVES.
!              --------------------------------


!*       1.1      U AND V.

      IF (CDCONF.NE.'P') THEN
        IVOR=1
        IDIV=2*NFLEVL+1
        IU=4*NFLEVL+1
        IV=6*NFLEVL+1

        CALL VDTUV(KM,NFLEVL,PEPSNM,PIA(1,IVOR),PIA(1,IDIV),PIA(1,IU),
     &             PIA(1,IV))
      ELSE
!       Post-processing of Wind :
        IF (NLEVUMOM.GT.0.AND.LFIT3) THEN
          IVOR=1
          IDIV=2*NLEVUMOM+1
          IU=4*NLEVUMOM+1
          IV=6*NLEVUMOM+1
          CALL VDTUV(KM,NLEVUMOM,PEPSNM,PIA(1,IVOR),PIA(1,IDIV),
     &               PIA(1,IU),PIA(1,IV))
        ENDIF
      ENDIF

!*       1.2   NORTH-SOUTH DERIVATIVES

      LLDERR=LLE(CDCONF,'F')
      IF(LADER.AND.LLDERR)THEN
        IF(LGRAQ) THEN
          IFTHER=NFTHER
        ELSE
          IFTHER=MIN(1,NFTHER)
        ENDIF
        IPS=8*NFLEVL+1
        IPSD=8*NFLEVL+2*NPSP+2*NFLEVL*NFPASS+2*NFLEVL*NFTHER+1
        IFLDS=NPSP+NFPASS*NFLEVL+IFTHER*NFLEVL
        CALL SPNSDE(KM,IFLDS,PEPSNM,PIA(1,IPS),PIA(1,IPSD))
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LTSPC1
