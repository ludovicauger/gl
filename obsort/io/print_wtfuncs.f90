      SUBROUTINE print_wtfuncs(log_io, method)
      implicit none
      integer, intent(in)                    :: log_io, method
! === END OF INTERFACE BLOCK ===

      character*80 formula(6)
      integer j

      write(log_io,*)'    === The formula for weight calculation ==='
      write(log_io,*)'        Method no. ',method

      formula(:) = ' '

      select case (method)

      case (0)
         formula(1) = 'Weight = CMA-report or BUFR-message length'
         formula(2) = '  Note: Scaling factor will be ignored.'

      case (100)
         formula(1) = 'Weight = 1 (always since has no meaning)'
         formula(2) = 
     $        '  Each observation type is sorted independently.'
         formula(3) =
     $        '  Notes: No input parameters needed.'
         formula(4) =
     $        '         Applicable to CMA-driven sort only.'

      case (1)
         formula(1) = 
     $        'Weight = Scale x WF x CMA-report/BUFR-message length'
         formula(2) = 
     $        '  where weight factor (WF) is parameter number 2.'
         formula(3) =
     $        '  Only obs. type (in CMA-reports) or subtype (in BUFR)'
         formula(4) =
     $        '  has to be given as a first parameter.'

      case (101)
         formula(1) = 
     $        'Weight = Scale x WF x CMA-report/BUFR-message length'
         formula(2) = 
     $        '  where weight factor (WF) is parameter number 3.'
         formula(3) =
     $        '  Both obs- & codetype (CMA) and subtype & type (BUFR)'
         formula(4) =
     $        '  has to be given as first and second parameters.'

      case (2)
         formula(1) = 
     $        'Weight = Scale x WF x no. of CMA-bodies/BUFR-subsets'
         formula(2) =
     $        '  where weight factor (WF) is parameter number 2.'
         formula(3) =
     $        '  Only obs. type (in CMA-reports) or subtype (in BUFR)'
         formula(4) =
     $        '  has to be given as a first parameter.'

      case (102)
         formula(1) = 
     $        'Weight = Scale x WF x no. of CMA-bodies/BUFR-subsets'
         formula(2) =
     $        '  where weight factor (WF) is parameter number 3.'
         formula(3) =
     $        '  Both obs- & codetype (CMA) and subtype & type (BUFR)'
         formula(4) =
     $        '  has to be given as first and second parameters.'

      case (3)
         formula(1) =
     $   'Weight = Scale x [ a + b * p * L + c * (N - p * L) ]'
         formula(2) =
     $   '  where a,b,c,p,L-weight factors are parameters from 2 to 6,'
         formula(3) =
     $   '  and N is a number of CMA body entries.'
         formula(4) =
     $   '  Only obs. type has to be given as a first parameter.'
         formula(5) =
     $   '  Note: Only applicable for CMA-driven sorting.'

      case (103)
         formula(1) =
     $   'Weight = Scale x [ a + b * p * L + c * (N - p * L) ]'
         formula(2) =
     $   '  where a,b,c,p,L-weight factors are parameters from 3 to 7,'
         formula(3) =
     $   '  and N is a number of CMA body entries.'
         formula(4) =
     $   '  Obs. type has to be given as a first parameter and'
         formula(5) =
     $   '  codetype as a second parameter.'
         formula(6) =
     $   '  Note: Only applicable for CMA-driven sorting.'

      case(4)
         formula(1) =
     $        'Weight = Scale x [ a + b * N ]'
         formula(2) =
     $        '  where a and b are parameters from 1 to 2,'
         formula(3) =
     $        '  and N is a number of CMA body entries.'
         formula(4) =
     $        '  Only obs. type has to be given as a first parameter.'
         formula(5) =
     $        '  Note: Only applicable for CMA-driven sorting.'

      case(104)
         formula(1) =
     $   'Weight = Scale x [ a + b * N ]'
         formula(2) =
     $   '  where a and b are parameters from 2 to 3,'
         formula(3) =
     $   '  and N is a number of CMA body entries.'
         formula(4) =
     $   '  Obs. type has to be given as a first parameter and'
         formula(5) =
     $   '  codetype as a second parameter.'
         formula(6) =
     $   '  Note: Only applicable for CMA-driven sorting.'

      case(5)
         formula(1) =
     $   'Weight = Scale x [ a / N + b ]'
         formula(2) =
     $   '  where a and b are parameters from 2 to 3,'
         formula(3) =
     $   '  and N is global no. of CMA reports of particular obstype.'
         formula(4) =
     $   '  Only obs. type has to be given as a first parameter.'
         formula(5) =
     $   '  Note: Only applicable for CMA-driven sorting.'

      case(105)
         formula(1) =
     $   'Weight = Scale x [ a / N + b ]'
         formula(2) =
     $   '  where a and b are parameters from 3 to 4,'
         formula(3) =
     $   '  and N is global no. of CMA reports of particular obstype.'
         formula(4) =
     $   '  Obs. type has to be given as a first parameter and'
         formula(5) =
     $   '  codetype as a second parameter.'
         formula(6) =
     $   '  Note: Only applicable for CMA-driven sorting.'

      case (107)
         formula(1) = 'Weight = no. of body entries ("channels")'
         formula(2) = '     or  1 if non-SATEM (obstype=7)'
         formula(3) = 
     $        '  Each observation type is sorted independently,'
         formula(3) =
     $        ' except for SATEMs, where (obstype,codetype) matters.'
         formula(5) =
     $        '         Applicable to CMA-driven sort only.'

      case default
         formula(1) = '<undefined>'
         write(log_io,*)
     $        'PRINT_WTFUNCS: Undefined  weighting method#',method

      end select

      do j=1,size(formula)
         if (formula(j) /= ' ') then
            write(log_io,'(10x,a)') trim(formula(j))
         endif
      enddo
      write(log_io,*)

      END SUBROUTINE print_wtfuncs










