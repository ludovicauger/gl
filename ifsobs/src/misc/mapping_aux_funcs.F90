module mapping_aux_funcs
    use dbase_kinds_mod
    use ll_mod
    implicit none

contains
    function test_double(args) result(value)
        implicit none
        real(kind=jprl), allocatable, intent(in)            :: args(:)
        real(kind=jprl)                                     :: value

        value = args(1)*2.0
        
    end function test_double

    pure subroutine yymmdd_from_julian(julian, yyyy,mm,dd)
        ! Conversion from Gregorian yyyymmdd to Julian date.
        ! Based on Fliegel and van Flandern (1968).
        implicit none

        integer(kind=jpin), intent(in)     :: julian
        integer(kind=jpin), intent(out)    :: yyyy
        integer(kind=jpin), intent(out)    :: mm
        integer(kind=jpin), intent(out)    :: dd
        integer(kind=jpin)                 :: i,j,k,l,n

        l= julian+68569
        n= 4*l/146097
        l= l-(146097*n+3)/4
        i= 4000*(l+1)/1461001
        l= l-1461*i/4+31
        j= 80*l/2447
        k= l-2447*j/80
        l= j/11
        j= j+2-12*l
        i= 100*(n-49)+i+l

        yyyy = i
        mm   = j
        dd   = k

    end subroutine yymmdd_from_julian

    pure function julday_from_yyyymmdd(yyyy,mm,dd) result(julday)
        ! Conversion from Julian date to Gregorian yyyymmdd.
        ! Based on Fliegel and van Flandern (1968).
        implicit none

        integer(kind=jpin), intent(in)     :: yyyy
        integer(kind=jpin), intent(in)     :: mm
        integer(kind=jpin), intent(in)     :: dd
        integer(kind=jpin)                 :: julday
        integer(kind=jpin)                 :: i,j,k

        i = yyyy
        j = mm
        k = dd
        julday = k-32075+1461*(i+4800+(j-14)/12)/4+367*(j-2-(j-14)/12*12)/12-3*((i+4900+(j-14)/12)/100)/4

    end function julday_from_yyyymmdd

    function calc_date(args) result(yyyymmdd) 
        implicit none

        real(kind=jprl), intent(in)            :: args(:)
        real(kind=jprl)                        :: julday
        integer(kind=jpin)                     :: base_julday
        real(kind=jprl)                        :: yyyymmdd
        integer(kind=jpin)                     :: yyyy,mm,dd
        character(len=strlen)                  :: str_yyyymmdd

        julday = args(1)

        ! Extract reference date back into a string (packed into real here)
        str_yyyymmdd = transfer(args(2),str_yyyymmdd(1:10))

        ! Extract year month date from reference yyyymmdd
        read(str_yyyymmdd(1:4),'(i4)') yyyy
        read(str_yyyymmdd(5:6),'(i2)') mm
        read(str_yyyymmdd(7:8),'(i2)') dd

        ! Calculate reference julian day from yyyy,mm,dd
        base_julday = julday_from_yyyymmdd(yyyy,mm,dd)

        call yymmdd_from_julian(base_julday+int(julday,jpin), yyyy,mm,dd)
        yyyymmdd = real(dd + mm*100 + yyyy*10000,jprl)

    end function calc_date

    pure function calc_time(args) result(hhmmss)
        implicit none

        real(kind=jprl), intent(in)            :: args(:)
        real(kind=jprl)                        :: julday
        real(kind=jprl)                        :: base_yyyymmdd
        integer(kind=jpin)                     :: base_julday
        integer(kind=jpin)                     :: yyyymmdd
        integer(kind=jpin)                     :: hhmmss
        integer(kind=jpin)                     :: yyyy,mm,dd
        integer(kind=jpin)                     :: hh, mins, secs
        real(kind=jprl)                        :: decimal_hours, decimal_mins
        character(len=strlen)                  :: str_yyyymmdd

        ! Extract input arguments
        julday = args(1)
        base_yyyymmdd = args(2)

        ! Extract year month date from reference yyyymmdd
        write(str_yyyymmdd, '(I8)') int(base_yyyymmdd/1000000.,jpin)
        read(str_yyyymmdd(1:4),'(i4)') yyyy
        read(str_yyyymmdd(5:6),'(i2)') mm
        read(str_yyyymmdd(7:8),'(i2)') dd

        ! Calculate reference julian day from yyyy,mm,dd
        base_julday = julday_from_yyyymmdd(yyyy,mm,dd)

        ! Add on days since to reference julian day and calculate new yyyy,mm,dd
        call yymmdd_from_julian(base_julday+int(julday,jpin), yyyy,mm,dd)
        yyyymmdd = dd + mm*100 + yyyy*10000

        ! Calculate hhmmss
        decimal_hours = (julday-real(int(julday),jprl)) * 24.0
        hh   = int(decimal_hours)
        decimal_mins = (decimal_hours - real(int(decimal_hours),jprl))*60.
        mins = nint(decimal_mins)
        secs = int((decimal_mins - real(nint(decimal_mins),jprl))*60.)

        hhmmss = secs + mins*100 + hh*10000

    end function calc_time

    pure function calc_diff(args) result(diff)
        implicit none
        real(kind=jprl), intent(in)             :: args(:)
        real(kind=jprl)                         :: diff

        diff = args(2) - args(1)

    end function calc_diff

    pure function extract_hhmmss_gruan(in_str) result(hhmmss)
        implicit none
        character(len=*), intent(in)            :: in_str
        integer(kind=jpin)                      :: hh
        integer(kind=jpin)                      :: mm
        integer(kind=jpin)                      :: ss
        real(kind=jprl)                         :: hhmmss

        ! Input of the form "seconds since 2014-01-01T05:30:03"
        read(in_str(26:27),*) hh
        read(in_str(29:30),*) mm
        read(in_str(32:33),*) ss
        hhmmss = real(ss + mm*100 + hh*10000,jprl)

    end function extract_hhmmss_gruan

    pure function extract_yyyymmdd_gruan(in_str) result(yyyymmdd)
        implicit none
        character(len=*), intent(in)            :: in_str
        integer(kind=jpin)                      :: yyyy
        integer(kind=jpin)                      :: mm
        integer(kind=jpin)                      :: dd
        real(kind=jprl)                         :: yyyymmdd

        ! Input of the form "seconds since 2014-01-01T05:30:03"
        read(in_str(15:18),*) yyyy
        read(in_str(20:21),*) mm
        read(in_str(23:24),*) dd
        yyyymmdd = real(dd + mm*100 + yyyy*10000,jprl)

    end function extract_yyyymmdd_gruan


    function mtg_proxy_date(in_str) result(yyyymmdd)
        implicit none
        character(len=*), intent(in)            :: in_str
        integer(kind=jpin)                      :: yyyy
        integer(kind=jpin)                      :: mm
        integer(kind=jpin)                      :: dd
        real(kind=jprl)                         :: yyyymmdd
        integer(kind=jpin)                      :: i
        integer(kind=jpin)                      :: j
        integer(kind=jpin)                      :: n
        character(len=strlen)                   :: tmp_str

        ! Input of the form "IRS-PROXY-2-ATP-20161110123854Z-IASI-M01-20161110132642Z"
        tmp_str = in_str
        n = 4
        do i=1,n
           j = index(tmp_str,"-")
           tmp_str = tmp_str(j+1:)
        enddo
        j = index(tmp_str,"Z")
        tmp_str = tmp_str(:j-1)

        read(tmp_str(1:4),*) yyyy 
        read(tmp_str(5:6),*) mm
        read(tmp_str(7:8),*) dd

        yyyymmdd = real(dd + mm*100 + yyyy*10000,jprl)

    end function mtg_proxy_date

    function mtg_proxy_time(in_str) result(hhmmss)
        implicit none
        character(len=*), intent(in)            :: in_str
        integer(kind=jpin)                      :: hh
        integer(kind=jpin)                      :: mm
        integer(kind=jpin)                      :: ss
        real(kind=jprl)                         :: hhmmss
        integer(kind=jpin)                      :: i
        integer(kind=jpin)                      :: j
        integer(kind=jpin)                      :: n
        character(len=strlen)                   :: tmp_str

        ! Input of the form "IRS-PROXY-2-ATP-20161110123854Z-IASI-M01-20161110132642Z"
        tmp_str = in_str
        n = 4
        do i=1,n
           j = index(tmp_str,"-")
           tmp_str = tmp_str(j+1:)
        enddo
        j = index(tmp_str,"Z")
        tmp_str = tmp_str(:j-1)

        read(tmp_str(9:10),*)  hh
        read(tmp_str(11:12),*) mm
        read(tmp_str(13:14),*) ss

        hhmmss = real(ss + mm*100 + hh*10000,jprl)

    
    end function mtg_proxy_time

    function mtg_extract_satid(in_str) result(satid)
        implicit none
        character(len=*), intent(in)            :: in_str
        integer(kind=jpin)                      :: satid
        integer(kind=jpin)                      :: i
        integer(kind=jpin)                      :: j
        integer(kind=jpin)                      :: n
        integer(kind=jpin)                      :: id
        character(len=strlen)                   :: tmp_str

        ! Input of the form "IRS-PROXY-2-ATP-20161110123854Z-IASI-M01-20161110132642Z"
        !                    IRS-PROXY-2-ATP-20170119133527Z-CRIS-NPP-20170226233803Z       
        tmp_str = in_str

        n = 5
        do i=1,n
           j = index(tmp_str,"-")
           tmp_str = tmp_str(j+1:)
        enddo

        if (tmp_str(:1)=='C') then
           satid = 224
        else
           i = index(tmp_str,"IASI-M0")
           tmp_str = tmp_str(i+7:i+7)

           read(tmp_str(1:1),*) id
           if(id == 1) satid = 3
           if(id == 2) satid = 4

        end if

    end function mtg_extract_satid


end module mapping_aux_funcs
