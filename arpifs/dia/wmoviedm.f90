      SUBROUTINE WMOVIEDM (CDCOMM,KLEV,PFPDAT,KPARAM,KTYP)

!**** *WMOVIEDM* -

!     Purpose.
!     --------
!     Movies

!**   Interface.
!     ----------
!        *CALL* *WMOVIEDM(CDCOMM,KLEV,PFPDAT,KPARAM,KTYP)

!        Explicit arguments :     PFPDAT - Spectral array
!        --------------------


!     Method.
!     -------
!        See documentation



!     Author.
!     -------
!        Pascal Lamboley *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 92-06-02
!        Modified : 95-12-22 M.Hamrud    Change of ZWRK layout
!        Modified : 97-08-06 P. Lamboley format 4.2
!        Modified : 97-12-15 D. Giard call to espeeresm
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - removal of argument .FALSE. in 'CALL SPEREEDM'.
!         - removal of the last argument (.TRUE.) in 'CALL DIWRGRID'.
!        Phasing  :  98-12-13 M. Zitouni:Removed LMESSP,NSTAGP,NLOENG because
!                                        they were not used.
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT   ,NPPPSH
      USE YOMDIM   , ONLY : NDGLG    ,NDLON    ,NSPEC2   ,
     &            NDGUNG   ,NDGUXG   ,NDLUNG   ,NDLUXG   ,NDLSUR
      USE YOMPPC   , ONLY : MPLEV
      USE YOMDYN   , ONLY : TSTEP
      USE YOMCT3   , ONLY : NSTEP
      USE YOMGEM   , ONLY : NGPTOTG  ,NBDYSZ   ,
     &            NGPTOT
      USE YOMMP    , ONLY : MYPROC
      USE YOMOP    , ONLY : MAXFIELD ,NAGDIO

      IMPLICIT LOGICAL (L)
      CHARACTER CDCOMM*(*)
      INTEGER KLEV,ISEC,JI,JJ
      REAL PFPDAT (NSPEC2)
      REAL ZWRK(NBDYSZ)
      REAL ZTIME
      INTEGER (KIND=2) ISHORT(NGPTOTG)
      INTEGER IBITS,ICOMPRESS
      CHARACTER*30,POINTER :: CLCOMM(:)
      REAL,POINTER :: ZWRKG(:,:)
      REAL ZWRKGA(NGPTOTG)
      INTEGER,POINTER :: KGLEV(:)
      SAVE KGLEV,ZWRKG,CLCOMM

      IF (.NOT.ASSOCIATED(ZWRKG)) ALLOCATE (ZWRKG(NGPTOTG,MAXFIELD))
      IF (.NOT.ASSOCIATED(KGLEV)) ALLOCATE (KGLEV(MAXFIELD))
      IF (.NOT.ASSOCIATED(CLCOMM)) ALLOCATE (CLCOMM(MAXFIELD))

      IF (KTYP.EQ.1) THEN
        DO IFLD=1,KPARAM
          IOPROC=NAGDIO(1,IFLD)
          IF (MYPROC.LE.IOPROC) THEN
            INQUIRE (NPPPSH,OPENED=LLOPEN)
            IF (.NOT.LLOPEN) CALL WMOVIEH
!     Write out comments
            ISEC=NSTEP*TSTEP
            ZTIME=REAL(NSTEP)*TSTEP/3600.
            IF (KGLEV(IFLD).GE.0) THEN
            WRITE (NULOUT,100) CLCOMM(IFLD),ZTIME,ISEC,
     &             KGLEV(IFLD),MPLEV(KGLEV(IFLD))
            ELSE
!        KLEV=-1 : SEA PRESSURE (NO LEVEL !)
            WRITE (NULOUT,100) CLCOMM(IFLD),ZTIME,ISEC
            ENDIF
          ENDIF
        ENDDO
      ELSE
          CLCOMM(KPARAM)=CDCOMM
      ENDIF

100   FORMAT ('WMOVIE : WRITING ',A,'. TIME=',F6.2,' (',I8,'s).',:,
     &          ' LEVEL ',I2,' (',I6,' Pa ).')

      ZEPS=EPSILON(1.)*100.
      IBITS=16
      ICOMPRESS=0
      IDIMG=NDLON*(NDGLG+2)
      IF (KTYP.EQ.0) THEN
        IOPROC=NAGDIO(1,KPARAM)
        CALL SPEREEDM (1,1,PFPDAT,ZWRK)
        IF (MYPROC.NE.IOPROC) THEN
          KGLEV(KPARAM)=KLEV
          CALL DIWRGRID(IOPROC,KPARAM,0,NGPTOT,ZWRK)
        ELSE
          DO J=1,NGPTOT
            ZWRKG(J,KPARAM)=ZWRK(J)
          ENDDO
        ENDIF
      ELSE
        DO IFLD=1,KPARAM
          IOPROC=NAGDIO(1,IFLD)
          IF (MYPROC.EQ.IOPROC) THEN
            CALL DIWRGRID(IOPROC,KPARAM,1,IDIMG,ZWRKG(1,IFLD)) 
            ZMIN=ZWRKG(1,IFLD)
            ZMAX=ZMIN
            ZMIN=MIN(ZMIN,MINVAL(ZWRKG(1:NGPTOTG,IFLD)))
            ZMAX=MAX(ZMAX,MAXVAL(ZWRKG(1:NGPTOTG,IFLD)))
            IF (ZMAX-ZMIN.LT.ZEPS) THEN
              ZRA=1.
            ELSE
              ZRA=65534./(ZMAX-ZMIN)
            ENDIF
            ZRB=-ZRA*(ZMAX+ZMIN)*0.5
            IROF=1
            DO IROF=1,NGPTOTG
               ISHORT(IROF)=NINT(ZRA*ZWRKG(IROF,IFLD)+ZRB)
            ENDDO
            JLEV=MPLEV(KGLEV(IFLD))
            CALL WRIMOPH(NSTEP,TSTEP,JLEV,CLCOMM(IFLD),IBITS,
     &                   ICOMPRESS,ZRA,ZRB,ISHORT,NGPTOTG,NPPPSH)
          ENDIF 
        ENDDO
      ENDIF 

      RETURN
      END SUBROUTINE WMOVIEDM
