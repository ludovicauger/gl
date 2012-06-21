      SUBROUTINE OBSBOXES(PCMADDR1,KCMADDR1,PCMADDR2,KCMADDR2)

!**** SUBROUTINE OBSBOXES- EMULATED IFS COMMUNICATION FILE

!        D.VASILJEVIC     ECMWF     8/7/96

!     PURPOSE
!     -------

!        EMULATE IFS COMMUNICATION FILE

!**   INTERFACE
!     ---------

!        CALL OBSBOXES(PCMDDR1,KCMDDR1,PCMDDR2,KCMDDR2)
!     WHERE:
!           PCMDDR1 = CMA DDR1 (REAL) ARRAY
!           KCMDDR1 = CMA DDR1 (INTEGER) ARRAY
!           PCMDDR2 = CMA DDR2 (REAL) ARRAY
!           KCMDDR2 = CMA DDR2 (INTEGER) ARRAY

!        OBSBOXES IS CALLED BY SUBROUTINE MKCMASIN

!     METHOD
!     ------


!     EXTERNALS
!     ---------

!        ENDRUN  - ABORT RUN

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXDCL
      USE YOMCMDDR , ONLY : NCD1TM   ,NCD1MOT  ,NCD1TO   ,NCD1NSY  ,
     &            NCD1NAI  ,NCD1NSA  ,NCD1NDB  ,NCD1NTE  ,NCD1NPI  ,
     &            NCD1NSM  ,NCD1NT   ,NCD1NPA  ,NCD1SC   ,NCD1NRR  ,
     &            NCD1AL
      USE YOMIOD   , ONLY : NOUT
      USE distio   , only : get_next_unit

#include "implic.h"
      CHARACTER*14
     & filename(1)

!-----------------------------------------------------------------------

      REAL
     & PCMADDR1(NMXDCL  )  ,  PCMADDR2(NMXDCL  )

!-----------------------------------------------------------------------

      INTEGER
     & KCMADDR1(NMXDCL  )  ,  KCMADDR2(NMXDCL  )

!-----------------------------------------------------------------------

! Commented out by Sami Saarinen, 20/11/97 as it's a useless bit of code

!      WRITE(NOUT,'(''0ERROR IN OBSBOXES'')')
!      WRITE(NOUT,'('' THIS ROUTINE SHOULD HAVE NEVER BEEN CALLED'',
!     &             '' IN A NON-FORTRAN-90 VERSION'')')
!      CALL ENDRUN

!*

!        1.             PRESET/INITIALISE
!                       -----------------

!     ifs_iounit  = 93
      call GET_NEXT_UNIT(ifs_iounit)

      filename(1) = 'IFS_FILE'
      write(NOUT,*)
     &     'Opening IFS communication file="'//
     &     trim(adjustl(filename(1)))//'" ...'
      open(ifs_iounit,file=filename(1),
     &     status='unknown',
     &     position='rewind')
!*
!-----------------------------------------------------------------------

!        2.             FIND OUT VARIOUS PARAMETERS
!                       ---------------------------


!*          2.1         NO. OF TIME SLOTS

      INOTIMSL =  KCMADDR1(NCD1TM  )
      IF(INOTIMSL.NE.1)      THEN
        WRITE(NOUT,'(''0ERROR IN OBSBOXES'')')
        WRITE(NOUT,'('' UNEXPECTED NO. OF TIME SLOTS:'',I10)') INOTIMSL
        CALL ENDRUN
      ENDIF

!*          2.2         MAX. NO. OF OBS

      IMAXNOOB = KCMADDR1(NCD1TO  )

!*          2.3         OBS. LENGTH

      IDATALEN = KCMADDR1(NCD1AL  )

!*          2.4         NPROC, NPROCA AND NPROCB

      IPROC    =  1
      IPROCA   =  1
      IPROCB   =  1

!*          2.5         OBS. TYPES RANGE

      IMINOBTU =  1
      IMAXOBTU = KCMADDR1(NCD1MOT )

!*          2.6         BOX WEIGHT

      ZBOXWEIG = REAL(IDATALEN)
!*
!-----------------------------------------------------------------------

!        3.             OBS BOXES CREATION
!                       ------------------


!*          3.1         NO. OF TIME SLOTS, NO. OF OBS. AND
!                       TOTAL LEN.

      write(ifs_iounit,'(2i10,i16,a)')
     &     INOTIMSL,IMAXNOOB,
     &     IDATALEN,
     &     ' ! Total # of timeslots, total # of obs., total length'

!*          3.2         NO. OF PROCESSORS (NPROC), NPROCA AND NPROCB

      write(ifs_iounit,'(3i10,6x,a)')
     &     IPROC,IPROCA,IPROCB,
     &     ' ! # of procs; nprocA & nprocB'

!*          3.3         OBS. TYPES RANGE

      write(ifs_iounit,'(2i10,16x,a)')
     &     IMINOBTU,IMAXOBTU,
     &     ' ! Obstype range'

!*          3.4

      write(ifs_iounit,'(3a10,a13,a13,a15)')
     &     '!   Proc#','A-proc#','B-proc#','# of obs.',
     &     '    Length','Box weight'
      write(ifs_iounit,'(a,i3,a)')
     &     ' !   and # of obs. per obstype (the following ',
     &     IMAXOBTU - IMINOBTU + 1,
     &     ' entries)'

!*          3.4.1

      do jb = 1,IPROCB
        do ja = 1,IPROCA
          IDESTPR = (jb-1)*IPROCA + ja
          write(ifs_iounit,'(4i10,i16,f15.2)')
     &     IDESTPR,ja,jb,IMAXNOOB,
     &     IDATALEN,
     &     ZBOXWEIG
          write(ifs_iounit,'((10i10))')
     &     KCMADDR1(NCD1NSY )                   ,
     &     KCMADDR1(NCD1NAI )                   ,
     &     KCMADDR1(NCD1NSA )                   ,
     &     KCMADDR1(NCD1NDB )                   ,
     &     KCMADDR1(NCD1NTE )                   ,
     &     KCMADDR1(NCD1NPI )                   ,
     &     KCMADDR1(NCD1NSM )+KCMADDR1(NCD1NT  ),
     &     KCMADDR1(NCD1NPA )                   ,
     &     KCMADDR1(NCD1SC  )                   ,
     &     KCMADDR1(NCD1NRR )
        ENDDO
      ENDDO

!*          3.4.2

      do Jt = 1,INOTIMSL
        write(ifs_iounit,'(/,2i10,i16,a,i3,a)')
     &   jt, IMAXNOOB,
     &   IDATALEN,
     &   ' ! Timeslot#, # of obs., length'//
     &   ' & # of obs. per obstype'//
     &   ' (the next ',
     &   IMAXOBTU - IMINOBTU + 1,
     &   ' entries):'
        write(ifs_iounit,'((10i10))')
     &   KCMADDR1(NCD1NSY )                   ,
     &   KCMADDR1(NCD1NAI )                   ,
     &   KCMADDR1(NCD1NSA )                   ,
     &   KCMADDR1(NCD1NDB )                   ,
     &   KCMADDR1(NCD1NTE )                   ,
     &   KCMADDR1(NCD1NPI )                   ,
     &   KCMADDR1(NCD1NSM )+KCMADDR1(NCD1NT  ),
     &   KCMADDR1(NCD1NPA )                   ,
     &   KCMADDR1(NCD1SC  )                   ,
     &   KCMADDR1(NCD1NRR )
        write(ifs_iounit,'(a10,a13,a13,a16,4a9,a15)')
     &   '!   Proc#','# of obs.','    Length','    Address',
     &   'N/W-lat','N/W-lon','S/E-lat','S/E-lon','Box weight'
        write(ifs_iounit,'(a,i3,a)')
     &   ' !   and  # of obs. per obstype (the following ',
     &   IMAXOBTU - IMINOBTU + 1,
     &   ' entries)'
        do jb = 1,IprocB
          do ja = 1,IprocA
            IDESTPR = (jb-1)*IprocA + JA
            IDATAAD =   0
            ZNWLAT  =  90. * 1000000
            ZNWLON  =   0. * 1000000
            ZSELAT  = -90. * 1000000
            ZSELON  = 360. * 1000000
            write(ifs_iounit,'(2i10,2i16,-6p,4f9.3,0p,f15.2)')
     &       IDESTPR ,IMAXNOOB,
     &       IDATALEN,IDATAAD ,
     &       ZNWLAT                                    , ! N/W-lat
     &       ZNWLON                  , ! N/W-lon
     &       ZSELAT                                    , ! S/E-lat
     &       ZSELON                  , ! S/E-lon
     &       ZBOXWEIG
            write(ifs_iounit,'((10i10))')
     &       KCMADDR1(NCD1NSY )                   ,
     &       KCMADDR1(NCD1NAI )                   ,
     &       KCMADDR1(NCD1NSA )                   ,
     &       KCMADDR1(NCD1NDB )                   ,
     &       KCMADDR1(NCD1NTE )                   ,
     &       KCMADDR1(NCD1NPI )                   ,
     &       KCMADDR1(NCD1NSM )+KCMADDR1(NCD1NT  ),
     &       KCMADDR1(NCD1NPA )                   ,
     &       KCMADDR1(NCD1SC  )                   ,
     &       KCMADDR1(NCD1NRR )
          ENDDO
        ENDDO
      ENDDO
!*
!-----------------------------------------------------------------------

!        4.             FINISH OFF
!                       ----------

      close(ifs_iounit)

!*
!-----------------------------------------------------------------------

!        5.             RETURN
!                       ------

      RETURN
      END SUBROUTINE OBSBOXES
