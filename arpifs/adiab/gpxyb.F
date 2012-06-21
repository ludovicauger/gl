#ifdef VPP
@FORTRAN OPT(E)
#endif
      SUBROUTINE GPXYB(KPROMA,KSTART,KPROF,KFLEV,PVDELB,PVC
     &    ,PRES,PDELP,PRDELP,PLNPR,PALPH,PRTGR
     &    ,PRPRES,PRPP)

!**** *GPXYB* - Computes auxillary arrays

!     Purpose.
!     --------
!           COMPUTES AUXILLARY ARRAYS RELATED TO THE HYBRID COORDINATE

!**   Interface.
!     ----------
!        *CALL* *GPXYB(..)

!        Explicit arguments :
!        --------------------
!     KPROMA : dimensioning
!     KSTART : start of work
!     KPROF  : depth of work
!     KFLEV     : vert. dimensioning

!     PVDELB(KPROMA,0:KFLEV) : related to vert. coordinate        (input)
!     PVC   (KPROMA,0:KFLEV) :  "     "      "     "    "         (input)
!     PRES (KPROMA,0:KFLEV)  : HALF LEVEL PRESSURE                (input)
!     PDELP (KPROMA,KFLEV)   : PRESSURE DIFFERENCE ACROSS LAYERS  (output)
!     PRDELP(KPROMA,KFLEV)   : THEIR INVERSE                      (output)
!     PLNPR (KPROMA,KFLEV)   : LOGARITHM OF RATIO OF PRESSURE     (output)
!     PALPH (KPROMA,KFLEV)   : COEFFICIENTS OF THE HYDROSTATICS   (output)
!     PRTGR (KPROMA,KFLEV)   : FOR PRES. GRAD. TERM AND ENE. CONV.(output)
!     PRPRES(KPROMA,KFLEV)   : inverse of HALF LEVEL PRESSURE     (output)
!     PRPP  (KPROMA,KFLEV)   : inverse of PRES(J)*PRES(J-1)     (output)

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.      None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-02-04
!        Modified : 94-10-11 by Radmila Bubnova: correction in the case
!                            of the other approximation of d (ln p).
!     ------------------------------------------------------------------

      USE YOMDYN   , ONLY : NDLNPR   ,RHYDR0
      USE YOMCST   , ONLY : RD       ,RCVD

      IMPLICIT LOGICAL(L)


      REAL PRES(KPROMA,0:KFLEV)
      REAL PVDELB(KFLEV),PVC(KFLEV)
      REAL PDELP(KPROMA,KFLEV),PRDELP(KPROMA,KFLEV)
      REAL PLNPR(KPROMA,KFLEV),PALPH (KPROMA,KFLEV)
      REAL PRTGR(KPROMA,KFLEV)
      REAL PRPRES(KPROMA,KFLEV),PRPP(KPROMA,KFLEV)
!     ------------------------------------------------------------------

!*       0.    Level to begin normal computations
!              ----------------------------------

! This is introduced to allow the use of GPXYB without the implicit
! assumption that the top level input for pressure is 0 hPa. This
! is used in the surface observation operators where you do not want
! to compute geopotential at all model levels.
! The first block if is for economy (no do loop start up) and the second
! for safety.
      ZTOPPRES=0.1
      IF(PRES(KSTART,0).LE.ZTOPPRES)THEN
        IFIRST=2
      ELSE
        IFIRST=1
        DO JLON=KSTART,KPROF
          IF(PRES(JLON,0).LE.ZTOPPRES)then
            IFIRST=2
            GOTO 11
          ENDIF
        ENDDO
 11     CONTINUE
      ENDIF
!     ------------------------------------------------------------------

!*       1.    COMPUTES EVERYTHING.
!              --------------------


      IF(NDLNPR.EQ.0) THEN
        DO JLEV=IFIRST,KFLEV
          DO JLON=KSTART,KPROF
            PDELP (JLON,JLEV)=PRES(JLON,JLEV)-PRES(JLON,JLEV-1)
            PRDELP(JLON,JLEV)=1./PDELP(JLON,JLEV)
            PRPP  (JLON,JLEV)=1./(PRES(JLON,JLEV)*PRES(JLON,JLEV-1))
            PLNPR (JLON,JLEV)=LOG(PRES(JLON,JLEV)/PRES(JLON,JLEV-1))
            PALPH (JLON,JLEV)=1.-PRES(JLON,JLEV-1)*PRDELP(JLON,JLEV)
     &       *PLNPR(JLON,JLEV)
            PRTGR (JLON,JLEV)=PRDELP(JLON,JLEV)
     &       *(PVDELB(JLEV)+PVC(JLEV)*PLNPR(JLON,JLEV)*PRDELP(JLON,
     &  JLEV))
            PRPRES(JLON,JLEV)=1./PRES(JLON,JLEV)
          ENDDO
        ENDDO

        DO JLEV=1,IFIRST-1
          DO JLON=KSTART,KPROF
            PDELP (JLON,JLEV)=PRES(JLON,JLEV)-PRES(JLON,JLEV-1)
            PRDELP(JLON,JLEV)=1./PDELP(JLON,JLEV)
            PLNPR (JLON,JLEV)=LOG(PRES(JLON,1)/ZTOPPRES)
            PALPH (JLON,JLEV)=RHYDR0
            PRTGR (JLON,JLEV)=PRDELP(JLON,JLEV)*PVDELB(JLEV)
            PRPRES(JLON,JLEV)=1./PRES(JLON,1)
            PRPP  (JLON,JLEV)=1./(PRES(JLON,1)*ZTOPPRES)
          ENDDO
        ENDDO

      ELSEIF(NDLNPR.EQ.1) THEN

        DO JLEV=IFIRST,KFLEV
          DO JLON=KSTART,KPROF
            PDELP (JLON,JLEV)=PRES(JLON,JLEV)-PRES(JLON,JLEV-1)
            PRDELP(JLON,JLEV)=1./PDELP(JLON,JLEV)
            PRPP  (JLON,JLEV)=1./(PRES(JLON,JLEV)*PRES(JLON,JLEV-1))
            PLNPR (JLON,JLEV)=PDELP(JLON,JLEV)*SQRT(PRPP(JLON,JLEV))
            PALPH (JLON,JLEV)=1.-PRES(JLON,JLEV-1)*PRDELP(JLON,JLEV)
     &       *PLNPR(JLON,JLEV)
            PRTGR (JLON,JLEV)=PRDELP(JLON,JLEV)
     &       *(PVDELB(JLEV)+PVC(JLEV)*PLNPR(JLON,JLEV)*PRDELP(JLON,
     &  JLEV))
            PRPRES(JLON,JLEV)=1./PRES(JLON,JLEV)
          ENDDO
        ENDDO

        DO JLEV=1,IFIRST-1
          DO JLON=KSTART,KPROF
            PDELP (JLON,JLEV)=PRES(JLON,JLEV)
            PRDELP(JLON,JLEV)=1./PDELP(JLON,JLEV)
            PLNPR (JLON,JLEV)=2.+RCVD/RD
            PALPH (JLON,JLEV)=1.
            PRTGR (JLON,JLEV)=PRDELP(JLON,JLEV)*PVDELB(JLEV)
            PRPRES(JLON,JLEV)=1./PRES(JLON,1)
            PRPP  (JLON,JLEV)=(PLNPR(JLON,JLEV)*PRDELP(JLON,JLEV))**2
          ENDDO
        ENDDO

      ENDIF

! (PLNPR(JLON,1) AND PRPP(JLON,1) ARE A PRIORI NOT USED LATER)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GPXYB
