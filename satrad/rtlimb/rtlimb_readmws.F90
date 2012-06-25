Subroutine rtlimb_readmws( &
  errorstatus,             &
  kmyproc,                 &
  knproc,                  &
  klun)

  ! Routine to read a microwindow selection file into a selection 
  ! structure.
  ! 
  ! 04/2004     Niels Bormann     Original
  !---------------------------------------------

  Use rtlimb_const, Only :  &
        errorstatus_success,&
        errorstatus_info,   &
        errorstatus_warning,&
        errorstatus_fatal,&
        mxgas

  Use yomlimb, Only :   &
     y_limb_chan_sel, y_limb_chan_sel_t, y_limbgrp_table, y_limbgrp_t, nlimbgrp

  Use mod_rtlimb_cparam, Only :   &
        badval

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook
  USE MPL_MODULE, ONLY : MPL_BROADCAST
  Use yomancs, Only : nmdi

  Implicit None

#include "rtlimb_coeffname.h"
#include "rtlimb_errorreport.h"

  ! Arguments

  Integer(Kind=jpim),  Intent(out)     :: errorstatus    ! Error flag
  Integer(Kind=jpim),  Intent(in)      :: kmyproc        ! My PE
  Integer(Kind=jpim),  Intent(in)      :: knproc         ! Number of PEs
  Integer(Kind=jpim),  Intent(in)      :: klun           ! Reading unit

  ! Variables
  Type(y_limb_chan_sel_t), Pointer :: mw
  Type(y_limbgrp_t), Pointer       :: lt

  Real(Kind=jprb)    :: heights(100)
  Real(Kind=jprb)    :: hgt1  ! Lower MW altitude [km] for current MW
  Real(Kind=jprb)    :: hgt2  ! Upper MW altitude [km] for current MW
  Real(Kind=jprb)    :: hgtmsk! Altitude [km] of spectral mask 
  Real(Kind=jprb)    :: wno1  ! Lower Waveno [cm-1] for current MW
  Real(Kind=jprb)    :: wno2  ! Upper Waveno [cm-1] for current MW
  Real(Kind=jprb)    :: wnoiwn
  Real(Kind=jprb)    :: dum

  Integer(Kind=jpim), Allocatable :: ilmsk(:,:)
  Integer(Kind=jpim) :: kmw(7)
  Integer(Kind=jpim) :: instrument(3)
  Integer(Kind=jpim) :: msat
  Integer(Kind=jpim) :: nmw
  Integer(Kind=jpim) :: imw
  Integer(Kind=jpim) :: dnchan
  Integer(Kind=jpim) :: dnchan_max
  Integer(Kind=jpim) :: i
  Integer(Kind=jpim) :: j
  Integer(Kind=jpim) :: ihgt1(1)
  Integer(Kind=jpim) :: ihgt2(1)
  Integer(Kind=jpim) :: ichan
  Integer(Kind=jpim) :: ibuf   ! Wavenumber buffer index
  Integer(Kind=jpim) :: igrec  ! Counter for irregular grid records 
  Integer(Kind=jpim) :: nigs   ! Number of absorbers
  Integer(Kind=jpim) :: iigs   ! Counter for absorbers listed in database
  Integer(Kind=jpim) :: jigs   ! Secondary absorber counter
  Integer(Kind=jpim) :: imsk   ! Counter for spectral masks 
  Integer(Kind=jpim) :: irec   ! Record counter
  Integer(Kind=jpim) :: nmsk   ! Number of spectral masks for current MW
  Integer(Kind=jpim) :: nrec   ! Number of remaining records for current MW
  Integer(Kind=jpim) :: iofld
  Integer(Kind=jpim) :: ioproc
  Integer(Kind=jpim) :: itag
  Logical            :: lallo

  Character(Len = 80) :: record
  Character(Len = 6)  :: codgas(mxgas)
  Character(Len = 1), Allocatable :: tf(:)

  Logical, Allocatable            :: ldum(:)
  Logical                         :: ldum1(mxgas)

  Character (len=80) :: errMessage
  Character (len=14) :: NameOfRoutine = 'rtlimb_readmws'
  Real(Kind=jprb)    :: zhook_handle

 !
 !--------------------------------------

  !-------------------------------------
  ! 0. Some preparations
  !-------------------------------------

  If (lhook) Call dr_hook('RTLIMB_READMWS',0,zhook_handle)
  heights = badval
  errorstatus = errorstatus_success

  iofld=1
  Do msat = 1, nlimbgrp

    lt => y_limbgrp_table(msat)

    If ( lt%rtcoef_pos == nmdi ) Cycle

    mw  => y_limb_chan_sel(lt%rtcoef_pos)
    mw%nchan   = 0
    mw%nheight = 0
    Nullify(mw%wno)
    Nullify(mw%msk_heights)
    Nullify(mw%msk)
    Nullify(mw%height_low)
    Nullify(mw%height_up)

    instrument(1)  = lt%rtseries
    instrument(2)  = lt%rtid 
    instrument(3)  = lt%sensor

    Call rtlimb_coeffname (errorstatus, instrument, mw%file)
    mw%file(1:6) = 'chnsel'
    errMessage  = 'Reading channel selection file '//Trim(mw%file)
    Call Rtlimb_ErrorReport (errorstatus_info, errMessage, NameOfRoutine)

    iofld=iofld+1
    ioproc=mod(iofld-1,knproc)+1

    Inquire( FILE = mw%file, EXIST = mw%active )

    If ( .Not. mw%active ) Then
      errMessage  = 'Missing channel selection file '//Trim(mw%file)
      Call Rtlimb_ErrorReport (errorstatus_warning, errMessage, NameOfRoutine)
      Cycle
    End If 

    If ( ioproc == kmyproc ) Then
    ! Read file on one PE

      !-------------------------------------
      ! 1. Read through file to get dimensions
      !-------------------------------------

      Open( Unit = klun, File = Trim(mw%file), Form = 'FORMATTED', &
       &    Status = 'OLD' )

      Do irec = 1, 16
        Read ( klun, '(A)' ) record
      End Do
      Read ( record(40:60), * ) nmw
      Read ( klun, '(A)' ) record

      mw%nchan   = 0
      mw%nheight = 0

      dnchan_max = 1

      Do imw = 1, nmw

        Read ( klun, * ) nrec
        Read ( klun, '(A)' ) record                          ! Load record m.2 
        nrec = nrec - 1
        Read ( record(31:60), * ) wno1, wno2, wnoiwn
        dnchan = Nint((wno2-wno1)/wnoiwn) + 1
        If ( dnchan > dnchan_max ) dnchan_max = dnchan
        mw%nchan = mw%nchan + dnchan
    
    ! Read record m.3
        Read ( klun, '(A)' ) record
        nrec = nrec - 1
        Read ( record(67:69), * ) nmsk
        Read ( record(77:80), * ) nigs
    !
    ! Read record m.3.1.0 and skip over any irregular grid information
        Read ( klun, '(A)' ) record
        nrec = nrec - 1
        Read ( record(1:10), '(I10)' ) igrec
        Do irec = 1, igrec
          Read ( klun, '(A)' ) record
        End Do
        nrec = nrec - igrec
    !
    ! Read spectral masks and store heights 
        Allocate(tf(dnchan))
        Do imsk = 1, nmsk
          Read ( klun, '(A)' ) record
          Read ( record(1:10), '(F10.1)' ) hgtmsk
          If ( mw%nheight == 0 ) Then
            mw%nheight = 1
            heights(mw%nheight) = hgtmsk
          Else
            If ( .Not. Any( heights(1:mw%nheight) == hgtmsk ) ) Then
              mw%nheight = mw%nheight + 1
              If ( mw%nheight > Size( heights ) ) Then
                errMessage  = 'Too many mask heights'
                Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
                If (lhook) Call dr_hook('RTLIMB_READMWS',1,zhook_handle)
                Return
              End If
              heights(mw%nheight) = hgtmsk
            End If
          End If
          Backspace ( klun ) 
          Read ( klun, '(10X,70A1)' ) ( tf(ibuf), ibuf = 1, dnchan )
          nrec = nrec - ( 1 + ( dnchan - 1 ) / 70 )   
        End Do
        Deallocate(tf)
    !
    ! Read list of absorbers into IMKGAS
    ! NB this is kept separate from the IDXGAS list (which is set by examining
    ! the non-zero error spectra) so that the output .lst file contains the 
    ! original absorber list read from the MW database.
        jigs = 0
        Do While ( jigs < nigs )
          Read ( klun, '(8X,9(2X,A6))' )                             &
            ( codgas(iigs), iigs = jigs+1, Min ( jigs+9, nigs ) )
          nrec = nrec - 1 
          jigs = jigs + 9
        End Do

    !
    ! Skip remaining records
        Do irec = nrec, 1, -1
          Read ( klun, '(A)' ) record
        End Do

      End Do

      !-------------------------------------
      ! 2. Set up arrays to hold information 
      !-------------------------------------

      If ( mw%nchan /= lt%nmxchan ) Then
        errMessage  = 'Number of channels in coef file inconsistent with channel selection '
        Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
        If (lhook) Call dr_hook('RTLIMB_READMWS',1,zhook_handle)
        Return
      End If

      Allocate( mw%wno(mw%nchan) )
      Allocate( mw%msk_heights(mw%nheight) )
      Do i = 1, mw%nheight
        Do j = mw%nheight, i+1, -1
          If ( heights(j) <  heights(j-1) ) Then
            dum          = heights(j)
            heights(j)   = heights(j-1)
            heights(j-1) = dum
          End If
        End Do
        mw%msk_heights(i) = heights(i)
      End Do
      Allocate( mw%msk(mw%nchan, mw%nheight) )
      mw%msk = .False.

      Allocate(mw%height_low(mw%nchan))
      Allocate(mw%height_up(mw%nchan))

      !-------------------------------------
      ! 3. Read information properly
      !-------------------------------------

      Rewind(klun)

      Do irec = 1, 17
        Read ( klun, '(A)' ) record
      End Do

      ichan = 1
      Allocate(tf(dnchan_max))
      Do imw = 1, nmw
        Read ( klun, * ) nrec
        Read ( klun, '(A)' ) record                          ! Load record m.2 
        nrec = nrec - 1
        Read ( record(31:60), * ) wno1, wno2, wnoiwn
        dnchan = Nint((wno2-wno1)/wnoiwn) + 1
        Do i = 1, dnchan
          mw%wno(ichan+i-1) = wno1 + (i-1) * wnoiwn
        End Do

    ! Read record m.3
        Read ( klun, '(A)' ) record
        nrec = nrec - 1
        Read ( record(21:31), '(F5.1,F6.1)' ) hgt1, hgt2
        mw%height_low(ichan:ichan+dnchan-1) = hgt1
        mw%height_up(ichan:ichan+dnchan-1)  = hgt2

        Read ( record(67:69), * ) nmsk
        Read ( record(77:80), * ) nigs
    !
    ! Read record m.3.1.0 and skip over any irregular grid information
        Read ( klun, '(A)' ) record
        nrec = nrec - 1
        Read ( record(1:10), '(I10)' ) igrec
        Do irec = 1, igrec
          Read ( klun, '(A)' ) record
        End Do
        nrec = nrec - igrec
    !
    ! Read spectral masks 

        ihgt2 = Maxloc(mw%msk_heights, Mask = mw%msk_heights <= hgt2)
        Do imsk = 1, nmsk
          Read ( klun, '(A)' ) record
          Read ( record(1:10), '(F10.1)' ) hgtmsk
          ihgt1 = Minloc(mw%msk_heights, Mask = mw%msk_heights == hgtmsk)
          Backspace ( klun ) 
          Read ( klun, '(10X,70A1)' ) ( tf(ibuf), ibuf = 1, dnchan )
          Do i = ihgt1(1), ihgt2(1)
            mw%msk(ichan:ichan+dnchan-1, i) = tf(1:dnchan) == 'T'
          End Do
          nrec = nrec - ( 1 + ( dnchan - 1 ) / 70 )   
        End Do

    !
    ! Read list of absorbers (information not stored)
        jigs = 0
        Do While ( jigs < nigs )
          Read ( klun, '(8X,9(2X,A6))' )                                 &
            ( codgas(iigs), iigs = jigs+1, Min ( jigs+9, nigs ) )
          nrec = nrec - 1 
          jigs = jigs + 9
        End Do

    !
    ! Skip remaining records
        Do irec = nrec, 1, -1
          Read ( klun, '(A)' ) record
        End Do

        ichan = ichan + dnchan
      End Do
      Deallocate(tf)

      Close(klun)

      mw%height_low  = mw%height_low*1000._jprb
      mw%height_up   = mw%height_up*1000._jprb
      mw%msk_heights = mw%msk_heights*1000._jprb

    End If

    !-------------------------------------
    ! 5. Sort
    !-------------------------------------

    Allocate( ldum(mw%nheight) )
    Do i = 1, mw%nchan
      Do j = 1, mw%nchan-i
        If( mw%wno(j) > mw%wno(j+1) ) Then
          dum         = mw%wno(j+1)
          mw%wno(j+1) = mw%wno(j)
          mw%wno(j)   = dum

          dum                = mw%height_low(j+1)
          mw%height_low(j+1) = mw%height_low(j)
          mw%height_low(j)   = dum

          dum               = mw%height_up(j+1)
          mw%height_up(j+1) = mw%height_up(j)
          mw%height_up(j)   = dum

          ldum(:)        = mw%msk(j+1, :)
          mw%msk(j+1, :) = mw%msk(j, :)
          mw%msk(j, :)   = ldum(:)

        End If
      End Do
    End Do
    Deallocate( ldum )

    !-------------------------------------
    ! 6. Distribute information to other PEs
    !-------------------------------------

    lallo = kmyproc.ne.ioproc

    If ( ioproc == kmyproc ) Then
      kmw(1) = mw%nchan
      kmw(2) = mw%nheight

      kmw(3:7) = 0
      If (Associated( mw%wno))         kmw(3)=1
      If (Associated( mw%msk_heights)) kmw(4)=1
      If (Associated( mw%msk)) Then
        kmw(5)=1
        Allocate(ilmsk(mw%nchan, mw%nheight))
        Where(mw%msk)
          ilmsk = 1
        ElseWhere
          ilmsk = 0
        End Where
      End If
      If (Associated( mw%height_low))  kmw(6)=1
      If (Associated( mw%height_up))   kmw(7)=1

    End If

    itag=7600
    call gstats(1766,2)
    Call MPL_BROADCAST(kmw(1:Size(kmw)),KROOT=ioproc,KTAG=itag+1,CDSTRING='rtlimb_readmws:')

    If (kmyproc.ne.ioproc) Then
      mw%nchan   = kmw(1)
      mw%nheight = kmw(2)
    End If

    If( kmw(3) == 1 ) Then
      If( lallo ) Allocate(mw%wno(mw%nchan))
      Call MPL_BROADCAST(mw%wno(1:mw%nchan),KROOT=ioproc,KTAG=itag+3,CDSTRING='rtlimb_readmws:')
    End If

    If( kmw(4) == 1 ) Then
      If( lallo ) Allocate(mw%msk_heights(mw%nheight))
      Call MPL_BROADCAST(mw%msk_heights(1:mw%nheight),KROOT=ioproc,KTAG=itag+4,CDSTRING='rtlimb_readmws:')
    End If

    If( kmw(5) == 1 ) Then
      If( lallo ) Then
        Allocate(mw%msk(mw%nchan, mw%nheight))
        Allocate(ilmsk(mw%nchan, mw%nheight))
      End If
      Call MPL_BROADCAST(ilmsk(1:mw%nchan,1:mw%nheight),KROOT=ioproc,KTAG=itag+5,CDSTRING='rtlimb_readmws:')
      mw%msk = ilmsk == 1
      Deallocate(ilmsk)
    End If

    If( kmw(6) == 1 ) Then
      If( lallo ) Allocate(mw%height_low(mw%nchan))
      Call MPL_BROADCAST(mw%height_low(1:mw%nchan),KROOT=ioproc,KTAG=itag+6,CDSTRING='rtlimb_readmws:')
    End If

    If( kmw(7) == 1 ) Then
      If( lallo ) Allocate(mw%height_up(mw%nchan))
      Call MPL_BROADCAST(mw%height_up(1:mw%nchan),KROOT=ioproc,KTAG=itag+7,CDSTRING='rtlimb_readmws:')
    End If
    call gstats(1766,3)

  End Do

  If (lhook) Call dr_hook('RTLIMB_READMWS',1,zhook_handle)

  Return

End Subroutine rtlimb_readmws
