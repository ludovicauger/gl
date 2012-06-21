      SUBROUTINE VMODEENERGY(KIOMASTER,KVMOD,KVMODPP,KCMAX,KUMCP,
     &                       KUMVMO,PKENERGYL,PKENERGY)

!**** *VMODEENERGY*  - Calculate global reproducible energy norms

!     Purpose.
!     --------
!           Calculate global reproducible kinetic energy

!**   Interface.
!     ----------
!        *CALL* *VMODEENERGY(...)*

!        Explicit arguments :
!        --------------------
!        KIONODE                : PE doing the summing and printing
!        KVMOD                  : Global number of vertical modes
!        KVMODPP                : Number of vertical modes on this PE
!        KCMAX                  : Wave number truncation limit
!        KUMCP                  : Number of waves on this PE
!        PKENERGYL              : Local contributions
!        PKENERGY               : Global contributions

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
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original  : 97-09-09
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : NPROC    ,NPROCA   ,NPROCB   ,LMESSP
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSETB   ,NUMPP    ,
     &            NPTRMS   ,NALLMS   ,NVMODIST
      USE YOMMPI   , ONLY : MREALT
      USE YOMLAP   , ONLY : MYMS
      USE YOMCT3   , ONLY : NSTEP
      USE YOMNMIA  , ONLY : NITNMI
      USE YOMTAG   , ONLY : MTAGKE

      IMPLICIT LOGICAL(L)
      INTEGER, INTENT(IN)  :: KIOMASTER, KVMOD, KVMODPP, KUMCP, KCMAX
      INTEGER, INTENT(IN)  :: KUMVMO(NPROCB)
      REAL,    INTENT(IN)  :: PKENERGYL(KUMCP,KVMODPP)
      REAL,    INTENT(OUT) :: PKENERGY(KVMOD)

      REAL ZGLOBAL(0:KCMAX,KVMOD)
      REAL ZCOMBUF((KCMAX+1)*KVMOD)


      IF (.NOT.LMESSP) THEN

!       For non-message passing a simple summation is done

        PKENERGY(:)=SUM(PKENERGYL(:,:),DIM=1)
      ELSE

!       For message passing a gathering of data on KIOMASTER is done

        ITAG=MTAGKE+NITNMI+NSTEP
        IF (MYPROC.NE.KIOMASTER) THEN
          ISENDLEN=SIZE(PKENERGYL)
          CALL MPE_SEND(PKENERGYL,ISENDLEN,MREALT,NPRCIDS(KIOMASTER),
     &                  ITAG,0,0,0,IERR)
          IF (IERR.LT.0) CALL ABOR1(' KENERGY : ERROR IN MPE_SEND')
        ELSE

!         Local contribution put in the right place

          DO JK=1,KVMODPP
            IMODE=NVMODIST(JK,MYSETB)
            DO JMLOC=1,KUMCP
              IM=MYMS(JMLOC) 
              ZGLOBAL(IM,IMODE)=PKENERGYL(JMLOC,JK)
            ENDDO
          ENDDO

!         Receive contributions from other PE's         

          ICOMLEN=SIZE(ZCOMBUF)
          DO JROF=1,NPROC-1
            CALL MPE_RECV(ZCOMBUF,ICOMLEN,MREALT,-1,ITAG,0,0,0,IMSGLEN,
     &                    IRECVID,ITAGR,IERR)
            IF (IERR.LT.0) CALL ABOR1('VMODEENERGY : ERROR IN MPE_RECV')

!           Determine what was received based on IRECVID

            IRECVSETA=MOD(IRECVID-1,NPROCA)+1
            IRECVSETB=(IRECVID-1)/NPROCA+1
            IRECVNVM=KUMVMO(IRECVSETB)
            IRECVNUMP=NUMPP(IRECVSETA)
            IEXPECTED=IRECVNVM*IRECVNUMP

            IF (IMSGLEN.NE.IEXPECTED) CALL ABOR1('VMODEENERGY : '//
     &        ' RECEIVED MESSAGE LENGTH OF WRONG SIZE')

!           Received contribution put in the right place

            DO JK=1,IRECVNVM
              IMODE=NVMODIST(JK,IRECVSETB)
              IOFF=(JK-1)*IRECVNUMP
              DO JMLOC=1,IRECVNUMP
                IM=NALLMS(NPTRMS(IRECVSETA)-1+JMLOC)
                ZGLOBAL(IM,IMODE)=ZCOMBUF(JMLOC+IOFF)
              ENDDO
            ENDDO
          ENDDO

!         Calculate total kinetic energy in a reproducible manner

          PKENERGY(:)=SUM(ZGLOBAL(:,:),DIM=1)

        ENDIF
        IF (NPROC.GT.1) THEN
          CALL MPE_BARRIER(IERR)
          IF( IERR.LT.0 )THEN
            CALL ABOR1(' VMODEENERGY: ERROR IN MPE_BARRIER')
          ENDIF
        ENDIF
      ENDIF

      END SUBROUTINE VMODEENERGY
