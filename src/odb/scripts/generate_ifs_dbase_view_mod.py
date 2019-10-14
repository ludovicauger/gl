import os
import sys
import glob

class Table(object):
   name        = ""
   isArray     = False
   arrDim      = None
   needs_postproc = False
   columns     = []

   def __init__(self):
      self.name        = ""
      self.isArray     = False
      self.arrDim      = None
      self.needs_postproc = False
      self.columns     = []

   def __str__(self):
      return "Table :: " + self.name + " :: " + " Dims : "+str(self.arrDim) 


class Column(object):
   name        = ""
   type        = ""
   description = ""
   isArray     = False
   arrDim      = None
   needs_postproc = False
   
   def __init__(self):
      self.name        = ""
      self.type        = ""
      self.description = ""
      self.isArray     = False
      self.arrDim      = None
      self.needs_postproc = False

   def __str__(self):
      return "Column :: " + self.name + " Type : " + self.type + " :: " + " Dims : "+str(self.arrDim) + self.description 


def detect_variable_declaration(line,var_dict):
    if (line.lower().split()[0] == "set"):
        varname = line.split()[1]
        varvalue = line.split("=")[1].replace(";","").split("//")[0]
        try:
            var_dict[varname] = varvalue
        except:
            pass   # a few nasty ifdef values passed in can't be dealt with this way so skip them

def detect_table_definition_start(line):
    inside_table_definition = False
    current_table = None

    if ("create table" in line.lower()):
        inside_table_definition = True

        current_table = Table()

        # Extract table name
        current_table.name = line.lower().split("create table")[1].split()[0].split("[")[0]

        # Detect table arrays
        if("[" in line):
            current_table.isArray = True
            
            # Extract array dimensions
            current_table.arrDim = line.split("[")[1].split("]")[0].replace("1:","")

            # Detect if variable used in array dimension specification
            if("$" in current_table.arrDim):
                current_table.needs_postproc = True

    return inside_table_definition, current_table

def detect_end_table_definition(line):
    return (");" in line)

def parse_column_definitions(line,current_table):
    mycol = Column()

    # Extract column name
    colname = line.split()[0]

    # Detect array column (from column name)
    if "[" and "]" in colname:
        contents = colname.split("[")
        colname = contents[0]
        coldims = contents[1].split("]")[0].replace("1:","")
        mycol.isArray = True
        mycol.arrDim  = coldims

        # Detect variable in array dimensions specification
        if "$" in mycol.arrDim:
            mycol.needs_postproc = True

    mycol.name = colname.lower()

    # Extract column type
    mycol.type = line.split()[1].replace(',','')

    # Detect TYPEOF() statements
    if "typeof" in mycol.type.lower():
        mycol.needs_postproc = True

    # Extract column description
    contents = line.split("//")
    if len(contents)>1:
        mycol.description = line.split("//")[1]

    return mycol


def evaluate_expression(arrDim,var_dict):
    #TODO: tidy up
    if("+" in arrDim):
        items = arrDim.split("+")
        if items[0].isdigit():
            expression = items[0] + "+" + var_dict[items[1]]
        elif items[1].isdigit():
            expression = items[1] + "+" + var_dict[items[0]]
    elif("-" in arrDim):
        items = arrDim.split("-")
        if items[0].isdigit():
            expression = items[0] + "-" + var_dict[items[1]]
        elif items[1].isdigit():
            expression = var_dict[items[0]] + "-" + items[1]

    return eval(expression)

def back_process_columns(tables,var_dict):
    itable = 0
    for table in tables:
        
        if table.needs_postproc:
           if "$" in table.arrDim:
              # Take the value from the variable value
              table.arrDim = var_dict[table.arrDim].replace(" ","").replace("\n","")
              table.needs_postproc = False

        icol = 0
        for column in table.columns:

            # Columns with dimensions written in terms of variables
            if column.arrDim is not None:
              if "$" in column.arrDim:

                if table.columns[icol].name != column.name: # Safety check
                    print "ERROR: programming error."
                    sys.exit(1)
           
                # Some dimensions are written as expressions which need evaluating
                if("+" in column.arrDim)or("-" in column.arrDim):
                    result = evaluate_expression(column.arrDim,var_dict)
                    table.columns[icol].arrDim = str(result)

                # Otherwise, just take the value from the variable value
                else:
                    table.columns[icol].arrDim = var_dict[column.arrDim].replace(" ","").replace("\n","")
                    table.columns[icol].needs_postproc = False

            icol += 1

        tables[itable] = table

        itable += 1

    return

def parse(file,tables,var_dict):
    f = open(file,"r")
    inside_table_definition = False
    for line in f:

        # Skip empty lines
        if line.replace(" ","").replace("\n","").replace("\t","") == "":
            continue

        # Skip comment lines
        if line.split()[0] == "//":
            continue

        # Detect variable declaration
        detect_variable_declaration(line,var_dict)

        # Detect beginning of table definition
        if not inside_table_definition:
            inside_table_definition, current_table = detect_table_definition_start(line)

            if inside_table_definition:
                continue  # skip onto the next line

        # Detect end of table definition
        if inside_table_definition:
            end_detected = detect_end_table_definition(line)
            if end_detected:
                # Store table in table list
                tables.append(current_table)

                inside_table_definition = False
                current_table = None

        # Parse columns inside table definition
        if inside_table_definition:
            mycol = parse_column_definitions(line,current_table)

            # Store column in list in Table object
            current_table.columns.append(mycol)

    f.close()

def create_ifs_dbase_view_mod(workdir):
    f = open("ifs_dbase_view_mod.F90_template","r")
    f2 = open(workdir+"/ifs_dbase_view_mod.F90","w")

    for line in f:
       if ("#include" in line):
          required_filename = line.replace('#include"','').replace('"','').replace("\n","")
          f3 = open(workdir+'/'+required_filename,"r")
          for l2 in f3:
             f2.write(l2)
          f3.close()
       else:
          f2.write(line)
     
    f2.close()
    f.close()

    return

def create_src_files(tables,workdir):

    f1 = open(workdir+"/ifsobs_schema_mod.F90","w")
    f2 = open(workdir+"/ifsobs_schema_tables.h","w")
    f3 = open(workdir+"/ifsobs_schema_init.h","w")

    f1.write("! PLEASE DO NOT EDIT THIS FILE; IT SHOULD BE AUTOMTATICALLY GENERATED USING odb/scripts/generate_ifs_dbase_view_mod.py\n")
    f1.write("module ifsobs_schema_mod\n")
    f1.write("use dbase_kinds_mod\n")
    f1.write("implicit none\n")

    for table in tables:
       if table.arrDim is not None:  # Only process non-array tables
          continue

       f2.write("        type("+table.name+"_table) :: "+table.name+"\n")
       f1.write("type "+table.name+"_table\n")
       for column in table.columns:
          if column.arrDim is not None: # Only process non-array columns
             continue
          f1.write("   real(kind=jprl), pointer :: "+column.name+"(:) => null()\n")
          f3.write('                   case("'+column.name+'@'+table.name+'")\n')
          f3.write('                      this%'+table.name+'%'+column.name + ' => this%data(:,i)\n')
       f1.write("end type "+table.name+"_table\n")
       f1.write("\n")

    f1.write("end module ifsobs_schema_mod\n")
    f1.close()
    f2.close()
    f3.close()

    return

if __name__ == "__main__":

    branchdir = '../..'

    # Set up working directory
    workdir = os.environ['TMPDIR'] + '/ifs_dbase_view'

    if not os.path.exists(workdir):
       os.makedirs(workdir)
    else:
       for filename in glob.glob(workdir+'/*F90'):
          os.remove(filename)

    col_dict = {}
    var_dict = {}
    tables = []

    filelist = glob.glob(branchdir+'/odb/ddl/*h')

    # Extract TABLE definitions from source code
    for file in filelist:
        parse(file,tables,var_dict)

    # Post-process array columns that used a variable in the declation to define their dimensions
    back_process_columns(tables,var_dict)

    create_src_files(tables,workdir)

    create_ifs_dbase_view_mod(workdir)


    print 'Processing complete.'
    print "Suggest you run the following commands to check that the script has produced sensible output:"
    print 'tkdiff ' + branchdir + '/ifs/module/ifs_dbase_view_mod.F90 '+workdir+'/ifs_dbase_view_mod.F90'
    print 'tkdiff ' + branchdir + '/ifs/module/ifsobs_schema_mod.F90 '+workdir+'/ifsobs_schema_mod.F90'
    print ''
    print 'If the modifications look sensible then please copy these files into your branch:'
    print ' cp '+workdir+'/ifs_dbase_view_mod.F90 ' + branchdir + '/ifs/module/.'
    print ' cp '+workdir+'/ifsobs_schema_mod.F90 ' + branchdir + '/ifs/module/.'


