      SUBROUTINE FPINT4(KFIELDS,KFLDROW,KGPST,KGPEND,KFPROMA,
     & KFLDSIZB,KFLDBUF,KFLDOFF,KDER,LDMISS,LDNRST,KBOX,KL0,PW,LDMASK,
     & PBUF,PROW)

#ifdef DOC

!**** *FPINT4*  - FULL-POS horizontal interpolator.

!     PURPOSE.
!     --------

!        Performs interpolations for each point of a row and for a set 
!        of fields.
!        Numbering of the points (I is the interpolation point):


!                             1        2       
!                                 (I)
!                             3        4 

!        Special case of "missing points" : 
!        should any surrounding point be missing, then the nearest "non-missing"
!        point is chosen instead of any interpolation.
!        Should all surrounding points be missing, then the resulting point is
!        considered to be missing as well(value = 0.)
!        NB : a "missing point" is "found" whenever the product of the surrounding 
!        points is less than 1.e-12 ... So beware of this esoteric option which 
!        is used, actually, only for computing the very non-scientific ICAO jet !


!**   INTERFACE.
!     ----------
!       *CALL* *FPINT4*

!        EXPLICIT ARGUMENTS
!        --------------------

!        INPUT:
!         KFIELDS  : number of fields to treat
!         KFLDROW  : number of fields in row.
!         KGPST    : first output point in row.
!         KGPEND   : last output point in row.
!         KFPROMA  : length of the output row.
!         KFLDSIZB : dimension of a field in the buffer.
!         KFLDBUF  : number of fields in input buffer
!         KFLDOFF  : offset between two consecutive fields in input buffer
!         KDER     : number of "boxes" for each field (used for
!                    "horizontal derivative" in stretched mode). 
!         LDMISS   : .TRUE. to use the nearest non-missing point if there 
!                    are missing points
!         LDNRST   : .TRUE. to replace interpolations by the search of 
!                    the nearest point
!         KBOX     : index of the subdomain each point belongs.
!                    Used for for pp. of stretched filtred derivatives.
!         KL0      : indexes of the western points, from north to south :
!                    4 points (n³1, 3)
!         PW       : weights for interpolations.
!         LDMASK   : logical mask : .TRUE. => no computation
!         PBUF     : buffer which contain the fields to interpolate.
!        OUTPUT:
!         PROW     : interpolated fields.

!        IMPLICIT ARGUMENTS
!        --------------------
!          None

!     METHOD.
!     -------
!        Horizontal interpolations : with 12, 4 or the nearest point(s).
!        can also be used for buffer transfer if there is no 
!        interpolations to perform.
!        Note that the adress of the input field may depend of the 
!        output point (in the case  field is considered as an 
!        "horizontal derivative".
!        Anyway, the computation is done only if the logical mask is .TRUE.

!     EXTERNALS.
!     ----------
!      None

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        See documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 98-09-07 from FPINT12
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)
      PARAMETER(JPW=4, JPL0=2)

      INTEGER, INTENT(IN) :: KFIELDS, KFLDROW, KFLDSIZB
      INTEGER, INTENT(IN) :: KGPST, KGPEND, KFPROMA, KDER(KFIELDS)
      INTEGER, INTENT(IN) :: KFLDBUF, KFLDOFF, KBOX(KFPROMA)
      INTEGER, INTENT(IN) :: KL0(KFPROMA,JPL0)
      LOGICAL, INTENT(IN) :: LDMISS(KFIELDS)
      LOGICAL, INTENT(IN) :: LDNRST(KFIELDS), LDMASK(KFIELDS)
      REAL,    INTENT(IN) :: PW(KFPROMA,JPW), PBUF(KFLDSIZB*KFLDBUF)

      REAL,    INTENT(OUT) :: PROW(KFPROMA,KFLDROW)

!     IADD : field index in input buffer.
!     ZBUF : local copy of surrounding points
!     ZPROD: product of the surrounding points
!     INRST: location in input buffer of the points with highest weight 

      INTEGER IADD(KFPROMA), IMAX(1), INRST(KFPROMA), IADDFLD(KFIELDS)
      REAL, ALLOCATABLE :: ZBUF(:,:), ZPROD(:)

!     ------------------------------------------------------------------

!*    1. SET FIELDS ADRESSES IN INPUT BUFFER
!        -----------------------------------

      IADDFLD(1)=0
      DO JF = 2, KFIELDS
        IADDFLD(JF)=IADDFLD(JF-1) + KDER(JF-1)
      ENDDO
      IF (KFLDBUF.LT.IADDFLD(KFIELDS)+KDER(KFIELDS)) THEN
        CALL ABOR1('FPINT12 : INTERNAL ERROR IADDFLD')
      ENDIF


*     2.  SEARCH FOR NEAREST POINT IF NEEDED
!         ----------------------------------

      DO JF = 1, KFIELDS
        IF (LDNRST(JF)) THEN
          DO JI=KGPST,KGPEND
            IMAX=MAXLOC(PW(JI,1:JPW))
            IF     (IMAX(1).EQ.1) THEN
              INRST(JI)=KL0(JI,1)+1
            ELSEIF (IMAX(1).EQ.2) THEN
              INRST(JI)=KL0(JI,1)+2
            ELSEIF (IMAX(1).EQ.3) THEN
              INRST(JI)=KL0(JI,2)+1
            ELSEIF (IMAX(1).EQ.4) THEN
              INRST(JI)=KL0(JI,2)+2
            ENDIF
          ENDDO
          EXIT
        ENDIF
      ENDDO


!*    3. LOOP ON ALL FIELDS
!        ------------------

      DO JF = 1, KFIELDS

!*      3.1 SKIP THE FIELD IF THE LOGICAL MASK IS .FALSE.

        IF (LDMASK(JF)) THEN
          CYCLE
        ENDIF

!*      3.2 COMPUTE INPUT FIELD ADRESS

!       IDER=0, or 1 if derivative
        IDER=MIN(KDER(JF)-1,1)
        DO JI=KGPST,KGPEND
          IADD(JI)=KFLDOFF*(IADDFLD(JF)+(KBOX(JI)-1)*IDER)
        ENDDO

!*      3.3 COMPUTE OUTPUT POINT

        IF (.NOT.LDNRST(JF)) THEN
          DO JI=KGPST,KGPEND
            PROW(JI,JF)=( PW(JI, 1)*PBUF(IADD(JI)+KL0(JI,1)+1)
     &                  + PW(JI, 2)*PBUF(IADD(JI)+KL0(JI,1)+2)
     &                  + PW(JI, 3)*PBUF(IADD(JI)+KL0(JI,2)+1)
     &                  + PW(JI, 4)*PBUF(IADD(JI)+KL0(JI,2)+2) )
          ENDDO
          IF (LDMISS(JF)) THEN
            ALLOCATE(ZBUF(KFPROMA,JPW))
            DO JI=KGPST,KGPEND
              ZBUF(JI, 1)=PBUF(IADD(JI)+KL0(JI,1)+1)
              ZBUF(JI, 2)=PBUF(IADD(JI)+KL0(JI,1)+2)
              ZBUF(JI, 3)=PBUF(IADD(JI)+KL0(JI,2)+1)
              ZBUF(JI, 4)=PBUF(IADD(JI)+KL0(JI,2)+2)
            ENDDO
            ALLOCATE(ZPROD(KFPROMA))
            ZPROD(:)=1.
            ZEPS=1.E-12
            DO JW=1,JPW
              ZPROD(KGPST:KGPEND)=ZPROD(KGPST:KGPEND)
     &                           *ZBUF(KGPST:KGPEND,JW)
            ENDDO
            DO JI=KGPST,KGPEND
              IF (ZPROD(JI).LT.ZEPS) THEN
                IMAX=MAXLOC(PW(JI,1:JPW))
                PROW(JI,JF) = ZBUF(JI,IMAX(1))
              ENDIF
            ENDDO
            DEALLOCATE(ZBUF)
            DEALLOCATE(ZPROD)
          ENDIF
        ELSE
          DO JI=KGPST,KGPEND
            PROW(JI,JF) = PBUF(IADD(JI)+INRST(JI))
          ENDDO
        ENDIF

      ENDDO
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE FPINT4
