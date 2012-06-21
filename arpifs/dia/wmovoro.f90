      SUBROUTINE WMOVORO(POROG)

!**** *WMOVORO* -

!     Purpose.
!     --------
!     Output orography as first field of a movie file

!**   Interface.
!     ----------
!        *CALL* *WMOVORO*

!        Explicit arguments :     none
!        --------------------


!     Method.
!     -------
!        See documentation



!     Author.
!     -------
!        Yves Bouteloup  *METEO-FRANCE*   (like WMOVIE)

!     Modifications.
!     --------------
!        Original : 93-04-01
!        Modified : 97-08-06 P. Lamboley format 4.2
!        Modified : 98-03-13 VALPARAISO
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of the last argument (.TRUE.) in 'CALL DIWRGRID'.
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT   ,NPPPSH
      USE YOMCT0   , ONLY : LELAM    ,LMESSP   ,NPROC
      USE YOMDIM   , ONLY : NDGLG    ,NDGUNG   ,NDGUXG   ,NDLUNG   ,
     &            NDLUXG   ,NDLSUR   ,NDLON
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDYN   , ONLY : TSTEP
      USE YOMGEM   , ONLY : NLOENG   ,NGPTOTG  ,NGPTOT   ,NSTAGP
      USE YOMMP    , ONLY : MYPROC

      IMPLICIT LOGICAL (L)
      CHARACTER CLCOMM *30
      INTEGER ISEC,JI,JJ
      INTEGER (KIND=2) ISHORT(NGPTOTG)
      INTEGER (KIND=4) ILEV,IBITS,ICOMPRESS
      REAL ZPOROGA(NGPTOTG) , ZPOROGG(NGPTOTG)
      REAL POROG(NGPTOT)
      REAL ZTIME

      IOPROC=1

!     RECV GLOBAL FIELDS ZFTHSORG

      IF (LMESSP) THEN
        IF (MYPROC.NE.IOPROC) THEN
          CALL DIWRGRID(IOPROC,1,0,NGPTOT,POROG)
        ELSE
          ZPOROGG(1:NGPTOT)=POROG(1:NGPTOT)
          IF (NPROC.GT.1)
     &        CALL DIWRGRID(IOPROC,1,1,NGPTOTG,ZPOROGG)
        ENDIF
      ELSE
        JROF=0
        DO JGL=1,NDGLG
          DO JLON=1,NLOENG(JGL)
            JROF=JROF+1
            ZPOROGG(JROF)=POROG(JLON+NSTAGP(JGL))
          ENDDO
        ENDDO
      ENDIF

      IF (MYPROC.EQ.IOPROC.OR..NOT.LMESSP) THEN
        INQUIRE (NPPPSH,OPENED=LLOPEN)
        IF (.NOT.LLOPEN) CALL WMOVIEH

!       Write out comments
        CLCOMM='OROGRAPHY'
        ISEC=NSTEP*TSTEP
        ZTIME=REAL(NSTEP)*TSTEP/3600.
        WRITE (NULOUT,100) CLCOMM,ZTIME,ISEC
100     FORMAT ('WMOVIE : WRITING ',A,'. TIME=',F6.2,' (',I8,'s).' )

        ILEV=0
        ZEPS=EPSILON(1.)*100.
        IBITS=16
        ICOMPRESS=0
        IF (.NOT.LELAM) THEN
          ZMIN=ZPOROGG(1)
          ZMAX=ZMIN
          ZMIN=MIN(ZMIN,MINVAL(ZPOROGG(1:NGPTOTG))) 
          ZMAX=MAX(ZMAX,MAXVAL(ZPOROGG(1:NGPTOTG))) 
          IF (ZMAX-ZMIN.LT.ZEPS) THEN
            ZRA=1.
          ELSE
            ZRA=65534./(ZMAX-ZMIN)
          ENDIF
          ZRB=-ZRA*(ZMAX+ZMIN)*0.5
          IROF=1
          DO IROF=1,NGPTOTG
              ISHORT(IROF)=NINT(ZRA*ZPOROGG(IROF)+ZRB)
          ENDDO
          CALL WRIMOPH(NSTEP,TSTEP,ILEV,CLCOMM,IBITS,ICOMPRESS,ZRA,
     &           ZRB,ISHORT,NGPTOTG,NPPPSH)

        ELSE
          IROF=0
          KGL=NDLON
          DO JGL=NDGUNG,NDGUXG
            DO JLON=NDLUNG,NDLUXG
              IROF=IROF+1
              ZPOROGA(IROF)=ZPOROGG(KGL*(JGL-NDGUNG)+JLON)
            ENDDO
          ENDDO
          ZMIN=ZPOROGA(1)
          ZMAX=ZMIN
          KGPTOTA=(NDLUXG-NDLUNG+1)*(NDGUXG-NDGUNG+1)
          ZMIN=MIN(ZMIN,MINVAL(ZPOROGA(1:KGPTOTA)))
          ZMAX=MAX(ZMAX,MAXVAL(ZPOROGA(1:KGPTOTA))) 
          IF (ZMAX-ZMIN.LT.ZEPS) THEN
            ZRA=1.
          ELSE
            ZRA=65534./(ZMAX-ZMIN)
          ENDIF
          ZRB=-ZRA*(ZMAX+ZMIN)*0.5
          IROF=1
          DO IROF=1,KGPTOTA
             ISHORT(IROF)=NINT(ZRA*ZPOROGA(IROF)+ZRB)
          ENDDO

          CALL WRIMOPH(NSTEP,TSTEP,ILEV,CLCOMM,IBITS,ICOMPRESS,ZRA,
     &           ZRB,ISHORT,KGPTOTA,NPPPSH)
        ENDIF 

      ENDIF 
      RETURN
      END SUBROUTINE WMOVORO
