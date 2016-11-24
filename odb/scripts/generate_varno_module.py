'''
Auto-generate varno module based on varno.h

Peter Lean          March 2015
'''
import argparse

def is_number(s):
    try:
        float(s)
        return True
    except ValueError:
        return False

def translate_int(s):
    if int(s)==1:
        return 'one'
    if int(s)==2:
        return 'two'
    if int(s)==3:
        return 'three'
    if int(s)==4:
        return 'four'
    if int(s)==5:
        return 'five'
    if int(s)==6:
        return 'six'
    if int(s)==7:
        return 'seven'
    if int(s)==8:
        return 'eight'
    if int(s)==9:
        return 'nine'



def make_padding(mystring,n):
   '''
    Make padding so text is aligned as desired for tidy code
   '''
   padding = ''
   if len(mystring) < n:
      for i in xrange(n-len(mystring)):
         padding += ' '
   return padding



if __name__ == "__main__":

    # Parse user argument
    parser = argparse.ArgumentParser()
    parser.add_argument("input",  help="input branch directory name")
    args = parser.parse_args()

    branchdir = args.input

    include_metoffice_specific = False  # do you want to include varnos specific to the Met Office in this varno module?

    varno_filename = branchdir + '/odb/ddl/varno.h'

    out_filename = 'varno_module.F90'
    f_out = open(out_filename,"w")

    # Start constructing the module
    f_out.write('module varno_module\n')
    f_out.write('use parkind1,   only : jpim\n')
    f_out.write('implicit none\n\n')

    f_out.write('type odb_varno\n')

    maxnum = 0

    # Loop over lines in varno.h file
    for line in open(varno_filename,'r'):
       # The lines of interest begin with "SET"
       if line[0:3] == 'SET':
           # Strip out varno name
           varno_name = line.split('$')[1].split('=')[0].replace(' ','')
           if is_number(varno_name[0]):
                varno_name = translate_int(varno_name[0]) + varno_name[1:]

           # Strip out varno number
           varno_number = line.split('$')[1].split('=')[1].split(';')[0].replace(' ','')
           # Strip out comment describing the varno
           comment = line.split('=')[1].split(';')[1].split('//')[1].replace('\n','')
        
           # Construct the line for this varno in the module
           first_bit = '   integer(kind=jpim) :: '+varno_name
           padding = make_padding(first_bit,61)

           padding2 = make_padding(varno_number,3)
           maxnum = max(maxnum,int(varno_number))

           f_out.write(first_bit + padding + ' = '+ varno_number + padding2 + ' ! '+comment+'\n')
       # If chosen not to include Met Office specific varnos then exit loop after first comment line containing Met Office
       elif "Met Office" in line:
           if not include_metoffice_specific:
               break

    f_out.write('end type\n')
    f_out.write('type(odb_varno)    :: varno\n')
    f_out.write('\nINTEGER(KIND=JPIM), PARAMETER :: NVNUMAX = '+str(maxnum)+'\n\n')
    f_out.write('end module varno_module\n')

        

