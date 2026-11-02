# base class 
import numpy as np
import warnings
warnings.simplefilter('always')

def detectAsciiFile(fname, sniff_bytes=512):
    """ Detect whether a file starts with printable ASCII text (e.g. an ASCII data table)

    Used by DictNpArrayMix.fromfile() to catch ASCII files passed to the binary
    reader. Binary float/int records virtually always contain non-printable
    bytes within the first records, while ASCII tables written by savetxt() /
    printColumnAscii never do.

    Parameters
    ----------
    fname: string of filename or file handler
        paths are sniffed from the file start; a (seekable, binary-mode) file
        handler is sniffed from its current position and restored afterwards
        (that position is also where numpy.fromfile would start parsing)
    sniff_bytes: int (512)
        number of bytes to inspect

    Returns
    -------
    bool:
        True when the inspected bytes are all printable ASCII
        (0x20-0x7E plus tab/newline/carriage return) and the file is not empty;
        False for binary content, empty files, unreadable or non-seekable
        sources (including text-mode handles)
    """
    import os
    try:
        if isinstance(fname, (str, bytes, os.PathLike)):
            with open(fname, 'rb') as fp:
                chunk = fp.read(sniff_bytes)
        elif hasattr(fname, 'read') and hasattr(fname, 'seekable') and fname.seekable():
            pos = fname.tell()
            chunk = fname.read(sniff_bytes)
            fname.seek(pos)
        else:
            return False
    except (OSError, ValueError, TypeError):
        return False
    if (len(chunk) == 0):
        return False
    if isinstance(chunk, str):
        # text-mode handle: sniff the decoded characters directly
        return all((32 <= ord(c) < 127) or ord(c) in (9, 10, 13) for c in chunk)
    return all((32 <= c < 127) or c in (9, 10, 13) for c in chunk)

def _metaValueToken(value):
    """ Canonical sidecar token for a declared layout-parameter value
    (bool -> true/false, numpy scalar type -> its canonical short name,
    list/array -> comma-joined element tokens, else str). Shared by writers
    and readers, and by C++ producers that emit the same tokens. """
    _type_aliases = {np.float64: 'float64', np.float128: 'float128',
                     np.float32: 'float32', np.int64: 'int64', np.int32: 'int32'}
    if isinstance(value, bool):
        return 'true' if value else 'false'
    if isinstance(value, type):
        return _type_aliases.get(value, value.__name__)
    if isinstance(value, (list, tuple, np.ndarray)):
        return ','.join(_metaValueToken(v) for v in value)
    return str(value)


def _parseMetaToken(token):
    """ Parse a sidecar value token: 'true'/'false' -> bool, integer ->
    int, float -> float, comma-separated -> list (all-numeric lists become
    numpy arrays); anything else stays a string. Inverse of
    _metaValueToken for the generic (non-enumerable) parameters.
    Underscore-containing tokens are NEVER numeric: Python int()/float()
    accept PEP 515 digit grouping ('1_150' -> 1150.0), which would silently
    corrupt paired-value strings such as mass-range 'm1_m2' bins. """
    if token in ('true', 'false'):
        return (token == 'true')
    if ',' in token:
        parts = [p.strip() for p in token.split(',')]
        values = [_parseMetaToken(p) for p in parts]
        if all(isinstance(v, (int, float, np.floating)) and not isinstance(v, bool) for v in values):
            return np.array(values, dtype=np.float64)
        return values
    if '_' in token:
        return token
    try:
        return int(token)
    except ValueError:
        pass
    try:
        return float(token)
    except ValueError:
        return token


def _isNumericToken(token):
    """ True when the token parses as a float (data row vs title line).
    Underscore tokens are excluded: PEP 515 makes float('1_150') numeric,
    but such tokens are paired-value strings, not numbers. """
    if '_' in token:
        return False
    try:
        float(token)
        return True
    except ValueError:
        return False


class AmbiguousSchemaError(ValueError):
    """ The layout of a data source cannot be determined uniquely from the
    available information (no sidecar, colliding declared combinations, or
    no declared combination matches - e.g. data from an unsupported version).
    Raised by the layout-detection and concise-constructor machinery. """


class DictNpArrayMix:
    """ The basic class of data structure
        The member functions are initialized by provided keys in initial function
        Member functions can be accessed by using the stype of either Dictonary or numpy.ndarray
    """
    def __init__(self, keys, _dat=None, _offset=int(0), _append=False, **kwargs):
        """
        Parameters
        ----------
        keys: list of class member name and the corresponding types or numpy.ndarray shape
            Class members list description. Defined by inherited types
            For exmaple: keys=[['mass',numpy.float64],['pos',(numpy.float64,3)],['sub1',typename],['sub2',(typename,kwargs)]], will provide class members: mass (1D numpy.ndarray), pos ( 2D numpy.ndarray with a shape of (*,3)), sub1 (a class instance with the type of typename) and sub2 (a type based on DictNpArrayMix with additional keyword arguments, kwargs)
            some names are reserved and cannot be used, including 'host', 'initargs', 'keys', 'ncols', 'size'
        _dat: numpy.ndarray | type(self) | None
            If it is 2D numpy.ndarray type data, read data as readArray function
            If it is the same class type, copy the data 
            If it is None, initial class with empty data
        _offset: int (0)
            Reading column offset of _dat if it is 2D np.ndarray
        _append: bool (False)
            If true, append keys and ncols to the current class instead of create new class members
        kwargs: dict ()
            keyword arguments, defined by inherited types
        """
        self.initargs = kwargs.copy()
        if (not 'host' in self.__dict__.keys()):
            self.host = None
        if (not 'size' in self.__dict__.keys()):
            self.size = int(0)
        if (not 'ncols' in self.__dict__.keys()):
            self.ncols = int(0)

        if (_append): self.keys = self.keys + keys
        else: self.keys = keys.copy()
        if (issubclass(type(_dat), DictNpArrayMix)):
            icol = int(0)
            for key, parameter in keys:
                if key in self.__dict__.keys():
                    raise ValueError('The member name "%s" is reserved for specific purpose, please modify the name' % key)
                if (type(parameter) == type):
                    if (issubclass(parameter, DictNpArrayMix)):
                        self.__dict__[key] = parameter(_dat.__dict__[key], **kwargs)
                        self.__dict__[key].setHost(self)
                        icol += self.__dict__[key].ncols
                    else:
                        self.__dict__[key] = _dat.__dict__[key].copy()
                        icol += 1
                        #raise ValueError('Initial fail, unknown key type, should be inherience of  DictNpArrayMix, given ',parameter)
                elif (type(parameter)==tuple):
                    if (type(parameter[0]) == type) & (type(parameter[1]) == int):
                        self.__dict__[key] = _dat.__dict__[key].copy()
                        icol += parameter[1]
                    elif (type(parameter[0]) == type) & (type(parameter[1])==dict):
                        if(issubclass(parameter[0], DictNpArrayMix)):
                            self.__dict__[key] = parameter[0](_dat.__dict__[key], **{**kwargs, **parameter[1]})
                            self.__dict__[key].setHost(self)
                            icol += self.__dict__[key].ncols
                        else:
                            self.__dict__[key] = _dat.__dict__[key].copy()
                            icol += 1
                    else:
                        raise ValueError('Initial fail, unknown key type ',parameter[0],' and column count ', parameter[1] )
                else:
                    raise ValueError('Initial fail, unknown key parameter, should be DictNpArrayMix type name or value of int, given ',parameter)
            if (_append): self.ncols += int(icol)
            else: self.ncols = int(icol)
            self.size  = _dat.size
        elif (type(_dat)==np.ndarray):
            icol = _offset
            self.size = int(0)
            for key, parameter in keys:
                if key in self.__dict__.keys():
                    raise ValueError('The member name "%s" is reserved for specific purpose, please modify the name' % key)
                if (type(parameter) == type):
                    if (issubclass(parameter, DictNpArrayMix)):
                        self.__dict__[key] = parameter(_dat, icol, False, **kwargs)
                        self.__dict__[key].setHost(self)
                        icol += self.__dict__[key].ncols
                        self.size += self.__dict__[key].size*self.__dict__[key].ncols
                    else:
                        self.__dict__[key] = _dat[:,icol].astype(parameter)
                        icol += 1
                        self.size += self.__dict__[key].size
                        #raise ValueError('Initial fail, unknown key type, should be inherience of  DictNpArrayMix, given ',parameter)
                elif (type(parameter)==tuple):
                    if (type(parameter[0]) == type) & (type(parameter[1]) == int):
                        self.__dict__[key] = _dat[:,icol:icol+parameter[1]].astype(parameter[0])
                        icol += parameter[1]
                        self.size += self.__dict__[key].size
                    elif (type(parameter[0]) == type) & (type(parameter[1])==dict):
                        if(issubclass(parameter[0], DictNpArrayMix)):
                            self.__dict__[key] = parameter[0](_dat, icol, False, **{**kwargs, **parameter[1]})
                            self.__dict__[key].setHost(self)
                            icol += self.__dict__[key].ncols
                            self.size += self.__dict__[key].size*self.__dict__[key].ncols
                        else:
                            self.__dict__[key] = _dat[:,icol].astype(parameter[0])
                            icol += 1
                            self.size += self.__dict__[key].size
                    else:
                        raise ValueError('Initial fail, unknown key type ',parameter[0],' and column count ', parameter[1] )
                else:
                    raise ValueError('Initial fail, unknown key parameter, should be DictNpArrayMix type name or value of int, given ',parameter)
            icol -= _offset
            if (_append): self.ncols += int(icol)
            else: self.ncols = int(icol)
            self.size  = int(self.size/icol)
            if (self.size != _dat.shape[0]):
                raise ValueError('Reading error, final counted size ',self.size,' is not consistent with reading ndarray shape',_dat.shape[0])
        elif (_dat==None):
            icol = int(0)
            for key, parameter in keys:
                if (type(parameter) == type):
                    if (issubclass(parameter, DictNpArrayMix)):
                        self.__dict__[key] = parameter(**kwargs)
                        self.__dict__[key].setHost(self)
                        icol += self.__dict__[key].ncols
                    else:
                        self.__dict__[key] = np.empty(0).astype(parameter)
                        icol += 1
                        #raise ValueError('Initial fail, unknown key type, should be inherience of  DictNpArrayMix, given b',parameter)
                elif (type(parameter)==tuple):
                    if (type(parameter[0]) == type) & (type(parameter[1]) == int):
                        self.__dict__[key] = np.empty([0,parameter[1]]).astype(parameter[0])
                        icol += parameter[1]
                    elif (type(parameter[0]) == type) & (type(parameter[1])==dict):
                        if(issubclass(parameter[0], DictNpArrayMix)):
                            self.__dict__[key] = parameter[0](**{**kwargs, **parameter[1]})
                            self.__dict__[key].setHost(self)
                            icol += self.__dict__[key].ncols
                        else:
                            self.__dict__[key] = np.empty(0).astype(parameter[0])
                            icol += 1
                    else:
                        raise ValueError('Initial fail, unknown key type ',parameter[0],' and column count ', parameter[1] )
                else:
                    raise ValueError('Initial fail, unknown key parameter, should be DictNpArrayMix type name or value of int, given ',parameter)
            if (_append): self.ncols += int(icol)
            else: self.ncols = int(icol)
            self.size  = int(0)
        else:
            raise ValueError('Initial fail, date type should be ',type(self),' or np.ndarray, given ',type(_dat))

    def readArray(self, _dat, _offset=int(0), ncol_check=True, **kwargs):
        """ Read class member data from a 2D numpy.ndarray
        Parameters
        ----------
        _dat: numpy.ndarray 
            Read 2D array, rows are the event, columns are members. The class members are filled in the order of items in keys provided in the initial function.
            For exmaple: if keys are [['mass',1],['pos',3]], the member mass = _dat[:,_offset] and pos = _dat[:,_offset+1:_offset+3]
        _offset: int (0)
            Reading column offset of _dat if it is 2D np.ndarray
        ncol_check: bool (True)
            If True, check whether self.ncols (the number of columns in class) + _offset == _dat.shape[1] (the number of columns). If not equal, raise ValueError
        kwaygs: dict ()
            keyword arguments
        """
        if (self.ncols + _offset != _dat.shape[1]) & (ncol_check):
            raise ValueError('Reading %s: the reading data shape[1] or the number of columns (%d) mismatches the number of columns defined in the class instance (%d, column offset %d)! Check the keyword arguments of the reader against the producing data format (the reader layout keyword arguments must match the solver configuration that produced the data). To read a column subset on purpose, slice the input array first or pass ncol_check=False. Reader keyword arguments: %s' % (type(self).__name__, _dat.shape[1], self.ncols, _offset, self.initargs))

        icol = _offset
        self.size = int(0)
        for key, parameter in self.keys:
            if (type(parameter) == type):
                if (issubclass(parameter, DictNpArrayMix)):
                    self.__dict__[key].readArray(_dat, icol, False, **kwargs)
                    icol += self.__dict__[key].ncols
                    self.size += self.__dict__[key].size*self.__dict__[key].ncols
                else:
                    self.__dict__[key] = _dat[:,icol].astype(parameter)
                    icol += 1
                    self.size += self.__dict__[key].size
                    #raise ValueError('Initial fail, unknown key type, should be inherience of  DictNpArrayMix, given ',parameter)
            elif (type(parameter)==tuple):
                if (type(parameter[0]) == type) & (type(parameter[1]) == int):
                    self.__dict__[key] = _dat[:,icol:icol+parameter[1]].astype(parameter[0])
                    icol += parameter[1]
                    self.size += self.__dict__[key].size
                elif (type(parameter[0]) == type) & (type(parameter[1])==dict):
                    if(issubclass(parameter[0], DictNpArrayMix)):
                        self.__dict__[key].readArray(_dat, icol, False, **{**kwargs,**parameter[1]})
                        icol += self.__dict__[key].ncols
                        self.size += self.__dict__[key].size*self.__dict__[key].ncols
                    else:
                        self.__dict__[key] = _dat[:,icol].astype(parameter[0])
                        icol += 1
                        self.size += self.__dict__[key].size
                else:
                    raise ValueError('Initial fail, unknown key type ',parameter[0],' and column count ', parameter[1] )
            else:
                raise ValueError('Initial fail, unknown key parameter, should be DictNpArrayMix type name or value of int, given ',parameter)
        icol -= _offset
        self.size  = int(self.size/icol)
        if (self.size != _dat.shape[0]):
            raise ValueError('Reading error, final counted size ',self.size,' is not consistent with reading ndarray shape',_dat.shape[0])
        if (self.ncols != icol):
            raise ValueError('Column number inconsistence, self ncols ',self.ncols,' key ncols ', icol)

    def __getitem__(self, k):
        """ Map getitem to all members generated from the keys in the initial function, and return a new data filtered by k
        If the member is an inherited type of DictNpArrayMix, also map all sub-members if it.

        Parameters
        ----------
        k: filter
            The same type of arguments for numpy.ndarray.__getitem__
        """
        if (type(k)==str):
            sub_keys = k.split('.',maxsplit=1)
            if (len(sub_keys) == 2):
                return self.__dict__[sub_keys[0]][sub_keys[1]]
            else:
                return self.__dict__[k]
        else:
            cls_type = type(self)
            new_dat = cls_type(**self.initargs)
            new_dat.ncols = self.ncols
            new_dat.size = int(0)
            new_dat.keys = self.keys.copy()
            icol = int(0)
            for key_type in new_dat.keys:
                key = key_type[0]
                item = self.__dict__[key]
                if (type(item) == np.ndarray):
                    if item.shape[0]!=self.size:
                        raise ValueError('Member ',key,' size/dimension',item.shape, ' is not consistent with the data size',self.size)
                    new_dat.__dict__[key] = item[k]
                    new_dat.size += new_dat.__dict__[key].size
                    if (len(item.shape)>1): icol += item.shape[1]
                    else: icol += 1
                elif (issubclass(type(item), DictNpArrayMix)):
                    new_item = item[k]
                    new_dat.__dict__[key] = new_item
                    new_dat.size += new_item.size*new_item.ncols
                    icol += new_item.ncols
            new_dat.size = int(new_dat.size/new_dat.ncols)
            if (icol != new_dat.ncols):
                raise ValueError('Column number inconsistent, counted:',icol,' saved ncols:',new_dat.ncols,'keys:',new_dat.keys,'fileter: ',k,' original size:',self.size,' original ncols:',self.ncols)
            return new_dat

    def __setitem__(self, k, data):
        """ Map setitem to all members generated from the keys in the initial function
        If the member is an inherited type of DictNpArrayMix, also map all sub-members if it.

        Parameters
        ----------
        k: filter
            The same type of arguments for numpy.ndarray.__getitem__
        data: numpy.ndarray | DictNpArrayNix
            The new data to set
        """
        if (type(k)==str):
            self.__dict__[k] = data
        else:
            for key_type in self.keys:
                key = key_type[0]
                self.__dict__[key][k] = data[key]

    def copy(self):
        """ copy current class instance to a new one, similar to copy of numpy.ndarray
        Return: new class instance with copied values
        """
        self_type = type(self)
        new_dat = self_type(**self.initargs)
        for key, item in self.__dict__.items():
            if (key=='host'): continue
            if (hasattr(item, 'copy')):
                new_dat.__dict__[key] = self.__dict__[key].copy()
                if (issubclass(type(item), DictNpArrayMix)):
                    new_dat.__dict__[key].setHost(new_dat)
            else:
                new_dat.__dict__[key] = self.__dict__[key]
        return new_dat

    def repeat(self, repeats):
        """ repeat all class member elements by given repeat times, similar to numpy.repeat
        Return: new class instance with repeated elements

        Parameters:
        -----------
        repeats: int or numpy.ndarray(int)
           - If an integer is given all elements are repeated with given times
           - If an array is given, the array element is the repeating times of each element, respectively.
             The array size must be the same as the class size.
        """
        self_type = type(self)
        new_dat = self_type(**self.initargs)
        size_checker = None
        for key, item in self.__dict__.items():
            if (key=='host'): continue
            if (type(item) == np.ndarray):
                new_dat.__dict__[key] = np.repeat(self.__dict__[key], repeats, axis=0)
            elif (issubclass(type(item), DictNpArrayMix)):
                new_dat.__dict__[key] = self.__dict__[key].repeat(repeats)
                new_dat.__dict__[key].setHost(new_dat)
                if (size_checker == None): size_checker = new_dat.size
                elif (size_checker != new_dat.size):
                    raise ValueError('New class member size ',new_dat.size,' is not consistent with the first new member size ',size_checker)
            else:
                new_dat.__dict__[key] = self.__dict__[key]
        new_dat.size = size_checker

        return new_dat



    def operate(self, other, operator):
        """ apply operator to self and the other
        Parameters
        -----------
        other: a same class instance, an array or a value to be operated
        operator: numpy operator

        Return: 
        -----------
        new class instance with operated values
        """
        self_type = type(self)
        new_dat = self_type(**self.initargs)
        if (type(other) == self_type):
            if (not self.size == other.size):
                raise ValueError('Added two instances have different sizes: ',self.size,' and ', other.size)
            if (not self.ncols == other.ncols):
                raise ValueError('Added two instances have different ncols: ',self.ncols,' and ', other.ncols)
            for key, item in self.__dict__.items():
                if (key=='host'): continue
                if (type(item) == np.ndarray) | (issubclass(type(item), DictNpArrayMix)):
                    new_dat.__dict__[key] = operator(self.__dict__[key], other.__dict__[key])
                    if (issubclass(type(item), DictNpArrayMix)):
                        new_dat.__dict__[key].setHost(new_dat)
                else:
                    if (hasattr(item, 'copy')):
                        new_dat.__dict__[key] = self.__dict__[key].copy()
                    else:
                        new_dat.__dict__[key] = self.__dict__[key]
        else:
            for key, item in self.__dict__.items():
                if (key=='host'): continue
                if (type(item) == np.ndarray) | (issubclass(type(item), DictNpArrayMix)):
                    new_dat.__dict__[key] = operator(self.__dict__[key], other)
                    if (issubclass(type(item), DictNpArrayMix)):
                        new_dat.__dict__[key].setHost(new_dat)
                else:
                    if (hasattr(item, 'copy')):
                        new_dat.__dict__[key] = self.__dict__[key].copy()
                    else:
                        new_dat.__dict__[key] = self.__dict__[key]
        return new_dat

    def __add__(self, other):
        """
        Use operate function to add self and the other
        """
        return self.operate(other, np.add)

    def __sub__(self, other):
        """
        Use operate function to subtract self and the other
        """
        return self.operate(other, np.subtract)

    def __mul__(self, other):
        """
        Use operate function to multiply self and the other
        """
        return self.operate(other, np.multiply)

    def __truediv__(self, other):
        """
        Use operate function to truediv self and the other
        """
        return self.operate(other, np.true_divide)

    def __pow__(self, other):
        """
        Use operate function to get the other power of self
        """
        return self.operate(other, np.power)

    def __mod__(self, other):
        """
        Use operate function to mod self and the other
        """
        return self.operate(other, np.mod)

    def __modf__(self, other):
        """
        Use operate function to modf self and the other
        """
        return self.operate(other, np.modf)
    

#    def keys(self):
#        return self.__dict__.keys()

    def addNewMember(self, key, member):
        """ Add a new class member
            The ncols is updated also.
            Be careful if the target for adding members is a sub member, the ncols of its parent is not updated.
            This can cause issue for the parent when the size of data is needed to calculate.
            Thus after calling of this function, please also increase the ncols of parents for consistence.

        Parameters
        ----------
        key: string
            new member name
        member: numpy.ndarray | DictNpArrayNix
            data binding to the member, should be the same size as existing members in the class

        Return
        ---------
        Number of new columns, if the given member name already exists, return 0
        """
        new_key_flag = True
        key_index = int(-1)
        diff_ncols = int(0)
        for i in range(len(self.keys)):
            if (self.keys[i][0] == key):
                new_key_flag = False
                key_index = i
                member_old = self.__dict__[key]
                dimension  = int(1)
                if (type(member_old)==np.ndarray):
                    if len(member_old.shape)>1:
                        dimension = member_old.shape[1]
                elif (issubclass(type(member_old), DictNpArrayMix)):
                    dimension = member_old.ncols
                self.ncols -= dimension
                diff_ncols -= dimension
        if (new_key_flag) & (key in self.__dict__.keys()):
            raise ValueError('The member name "%s" is reserved for specific purpose, please modify the name' % key)

        self.__dict__[key] = member
        dimension = int(1)
        if (type(member)==np.ndarray):
            if len(member.shape)>1:
                dimension = member.shape[1]
                if (member.shape[0]==0):
                    if (new_key_flag): 
                        self.keys.append([key, (type(member.sum()), dimension)])
                    else:
                        self.keys[key_index][1] = (type(member.sum()), dimension)
                else:
                    if (new_key_flag): 
                        self.keys.append([key, (type(member[0,0]), dimension)])
                    else:
                        self.keys[key_index][1] = (type(member[0,0]), dimension)
            else:
                if (member.shape[0]==0):
                    if (new_key_flag): 
                        self.keys.append([key, type(member.sum())])
                    else:
                        self.keys[key_index][1] = type(member.sum())
                else:
                    if (new_key_flag): 
                        self.keys.append([key, type(member[0])])
                    else:
                        self.keys[key_index][1] = type(member[0])
            if (self.size != member.size/dimension):
                raise ValueError('New member has different size: ',member.size/dimension, ' host size: ',self.size)
        elif (issubclass(type(member), DictNpArrayMix)):
            self.__dict__[key].setHost(self)
            dimension = member.ncols
            if (new_key_flag): 
                self.keys.append([key,(type(member), member.initargs)])
            else:
                self.keys[key_index][1] = (type(member), member.initargs)
            if (self.size != member.size):
                raise ValueError('New member has different size: ',member.size, ' host size: ',self.size)
        else:
            raise ValueError('New member type should be np.ndarray or DictNpArrayMix, but given ',type(member))
        self.ncols += dimension
        diff_ncols += dimension
        self.updateHostNcols(diff_ncols)

        return diff_ncols
            
    def getherDataToArray(self, origin_format=True):
        """ gether all data to a 2D numpy.ndarray and return it
        An inverse function to readArray
        
        Parameters:
        --------------
        origin_format: if true, gether data to array with dtype from collectDtype function;
                       else gether data to float array (default: True)
        """
        if (origin_format):
            dt = self.collectDtype()
            dat_out = np.zeros((self.size,), dtype=dt)
            for key_type in self.keys:
                key = key_type[0]
                member = self.__dict__[key]
                if (type(member)==np.ndarray):
                    dat_out[key] = member
                elif (issubclass(type(member), DictNpArrayMix)):
                    sub_dat = member.getherDataToArray(origin_format)
                    for sub_key in sub_dat.dtype.names:
                        dat_out[key+'.'+sub_key] = sub_dat[sub_key]
            return dat_out
        else:
            dat_out=np.zeros([self.size,self.ncols])
            icol = int(0)
            for key_type in self.keys:
                key = key_type[0]
                member = self.__dict__[key]
                if (type(member)==np.ndarray):
                    if len(member.shape)>1:
                        dimension= member.shape[1]
                        if (dat_out.shape[0]!=member.shape[0]):
                            raise ValueError('Member ',key,' size,dimension ',member.shape,' is not consistent with data output size',dat_out.shape[0])
                        for k in range(dimension):
                            dat_out[:,icol] = member[:,k]
                            icol += 1
                    else:
                        dat_out[:,icol] = member
                        icol += 1
                elif (issubclass(type(member), DictNpArrayMix)):
                    ncols = member.ncols
                    dat_out[:,icol:icol+ncols] = member.getherDataToArray(origin_format)
                    icol += ncols
            return dat_out

    def getColumnInfo(self):
        """
        Get column position (counting from 0), key member name and data type of the reading data file.
        Output a list, each element is a tuple of the three parameters.
        All sub class members are resolved.
        """
        position = 0
        dt = self.collectDtype()
        column_info = []
        for key, par in dt:
            column_info.append((position, key, par))
            if type(par) == tuple:
                if (type(par[0]) == type) & (type(par[1]) == int):
                    position += par[1]
                else:
                    position += 1
            else:
                position += 1
        return column_info


    def generateTable(self, column_format=None, print_title=True, print_format='text', width=9, precision=2):
        """
        generate a string of table with defined column list and formats for printing

        Parameters
        column_format: list of tuple | None (None)
            a list of column label (class member name), format and column title, enclosed by tuple, for sub-member, use . to access
            For exmaple: [(key1,'%s', title1), (key2,'%12.7f', title2), (key3.subkey1,'%d', title3), (key3.subkey2,'%e',title4)] 
            if None, print all members using same width and precision
        print_title: bool (True)
            print title of keys
        print_format: string (text)
            text, latex, csv for different output format
        width: int (9)
            default width for each column if column_format is not provide, if key is longer than width, use key length +1 as width
        precision: int (2)
            default precision for each column if column_format is not provided
        """
        import re

        if self.size==0: return
        if column_format==None:
            column_format=[]
            dt = self.collectDtype()
            for key, par in dt:
                print_width = max(len(key)+1, width)
                if type(par) == tuple:
                    if (type(par[0]) == type) & (type(par[1]) == int):
                        for i in range(par[1]):
                            column_format.append( (key+'['+str(i)+']',f'%{max(len(key)+4,width)}.{precision}g', key+'['+str(i)+']') )
                    else:
                        column_format.append( (key,f'%{print_width}.{precision}g', key) )
                else:
                    if par==np.float64:
                        column_format.append( (key,f'%{print_width}.{precision}g', key) )
                    elif par==np.int32:
                        column_format.append( (key,f'%{print_width}d', key) )
                    elif par==np.int64:
                        column_format.append( (key,f'%{print_width}d', key) )
                    elif par==np.str_:
                        column_format.append( (key,f'%{print_width}s', key) )
                    else:
                        column_format.append( (key,f'%{print_width}s', key) )

        title=[]
        table=[]
        fmt_list=''
        fmt_title=''
        for key, fmt, name in column_format:
            keylst = key.split('.')
            dat_key=self
            for ikey in keylst:
                if '[' in ikey:
                    key_name, index = ikey.split('[')
                    index = int(index.split(']')[0])
                    dat_key = dat_key[key_name][:,index]
                else:
                    dat_key = dat_key[ikey]
            title.append(name)
            if '.' in fmt:
                fmt_title += re.sub('\\.[0-9]*[a-zA-Z]','s',fmt)
            else:
                fmt_title += re.sub('[a-zA-Z]','s',fmt)
            table.append(dat_key)
            fmt_list += fmt
            if (print_format=='latex'):
                fmt_title += ' &'
                fmt_list += ' &'
            elif (print_format=='csv'):
                fmt_title += ','
                fmt_list += ','
        if (print_format=='latex'):
            fmt_list = fmt_list[:-1] + '\\\\'
            fmt_title = fmt_title[:-1] + '\\\\'
        elif (print_format=='csv'):
            fmt_list = fmt_list[:-1]
            fmt_title = fmt_title[:-1]
        table=np.transpose(np.array(table))
        tab_string = ''
        if (print_format=='latex'):
            tab_string = '\\\\hline'
        if (print_title):
            tab_string += (fmt_title % tuple(title)) + '\n'
            if (print_format=='latex'):
                tab_string += '\\\\hline'
        for line in table:
            tab_string += fmt_list % tuple(line) + '\n'
        if (print_format=='latex'):
            tab_string += '\\\\hline'
        return tab_string
    
    def printTable(self, column_format=None, print_title=True, print_format='text', width=9, precision=2):
        """ print a table with defined column list and formats

        Parameters
        column_format: list of tuple | None (None)
            a list of column label (class member name), format and column title, enclosed by tuple, for sub-member, use . to access
            For exmaple: [(key1,'%s', title1), (key2,'%12.7f', title2), (key3.subkey1,'%d', title3), (key3.subkey2,'%e',title4)] 
            if None, print all members using same width and precision
        print_title: bool (True)
            print title of keys
        print_format: string (text)
            text, latex, csv for different output format
        width: int (9)
            default width for each column if column_format is not provide, if key is longer than width, use key length +1 as width
        precision: int (2)
            default precision for each column if column_format is not provided
        """
        tab_string = self.generateTable(column_format, print_title, print_format, width, precision)
        print(tab_string)

    def append(self, *_dat):
        """ Map the numpy.append function to each member
        Append the numpy.ndarray of each member in a group of input data to the corresponding member in self

        Parameters
        *_dat: inherited DictNpArrayMix
            The data should contain all members existing in the self 
        """
        #for idat in _dat:
        #    if (type(idat) != type(self)):
        #        raise ValueError('Initial fail, date type not consistent, type [0] is ',type(self),' given ',type(idat))
        data_with_self = [self]+list(_dat)
        for key, item in self.__dict__.items():
            if (key=='host'): continue
            if (type(item) == np.ndarray):
                if (len(item.shape)!=len(_dat[0][key].shape)):
                    raise ValueError('Appending data member ',key,' has shape',_dat[0][key].shape,' but self data has shape',item.shape)
                self.__dict__[key] = np.concatenate(tuple(map(lambda x:x.__dict__[key], data_with_self)))
            elif(issubclass(type(item), DictNpArrayMix)):
                self.__dict__[key].append(*tuple(map(lambda x:x.__dict__[key], _dat)))
        self.size += np.sum(tuple(map(lambda x:x.size, _dat)))
                
    def __repr__(self):
        return self.generateTable()
    
    def savetxt(self, fname, **kwargs):
        """ Save class member data to a file
        Use the getherDataToArray and then numpy.savetxt

        Parameters
        ----------
        fname: string of filename or file handler
        kwargs: dict
            keyword arguments for numpy.savetxt
        """
        dat_out= self.getherDataToArray(False)
        np.savetxt(fname, dat_out, **kwargs)

    def loadtxt(self, fname, **kwargs):
        """ Load class member data from a file
        Use numpy.loadtxt to read data and then use readArray

        Parameters
        ----------
        fname: string of filename or file handler
        kwargs: dict
            keyword arguments for numpy.loadtxt
        """
        try:
            dat_int = np.loadtxt(fname, ndmin=2, **kwargs)
        except UnicodeDecodeError as e:
            raise ValueError('Reading %s: loadtxt cannot decode the file as text (%s); it is likely in BINARY format. Use fromfile() for binary files or load() for .npy files.' % (type(self).__name__, e)) from e
        if (dat_int.size>0):
            self.readArray(dat_int, **kwargs)

    # ------------------------------------------------------------------
    # Layout-parameter schema detection (generic, solver-neutral)
    #
    # Readers whose column layout (keys) depends on constructor keyword
    # arguments declare those parameters in LAYOUT_PARAMS next to the
    # key-building code. The methods below enumerate the declared
    # combinations and resolve them against structural measurements of a
    # data source (ASCII column count and/or binary record size in bytes),
    # so schema detection needs no per-file-type maintenance: adding or
    # changing a layout parameter only updates the declaration.
    # ------------------------------------------------------------------

    #: name -> tuple of allowed values; the FIRST value of each tuple is the
    #: default (most plausible) one, used for the plausibility tier below.
    LAYOUT_PARAMS = {}

    #: names of non-enumerable per-run layout parameters (arrays, name
    #: lists) carried by the sidecar but never enumerated as candidates;
    #: values are parsed generically (bool/int/float/comma-list) and always
    #: merged from the sidecar
    LAYOUT_META_PARAMS = ()

    @classmethod
    def layoutCandidates(cls):
        """ All declared layout-parameter combinations (dict generator).

        Returns an empty generator when the class declares no layout
        parameters (fixed schema). """
        import itertools
        names = list(cls.LAYOUT_PARAMS.keys())
        if not names:
            return
        for values in itertools.product(*(cls.LAYOUT_PARAMS[name] for name in names)):
            yield dict(zip(names, values))

    @classmethod
    def layoutTier(cls, kwargs):
        """ Plausibility tier of a layout-parameter combination: the number of
        parameters set to a non-default (non-first-declared) value. Lower is
        more plausible when several combinations match a structure equally. """
        tier = 0
        for name, values in cls.LAYOUT_PARAMS.items():
            if kwargs.get(name, values[0]) != values[0]:
                tier += 1
        return tier

    @classmethod
    def _layoutMatches(cls, ncols=None, record_size=None):
        """ Layout-parameter combinations whose column layout matches the given
        structural measurements: the column count `ncols` (ASCII tables) and/or
        the binary record size in bytes `record_size` - either a single value or
        an iterable of allowed sizes (e.g. the divisors of a headerless file).

        Combinations producing the same measured layout are collapsed to one
        representative with the lowest plausibility tier; when only `ncols` is
        given, dtype-only differences collapse as well (an ASCII column count
        cannot separate precisions). Returns a list of kwargs dicts, empty when
        nothing matches.
        """
        representatives = {}
        for kw in cls.layoutCandidates():
            try:
                obj = cls(**dict(kw))
            except Exception:
                continue
            item = None
            if (ncols is not None) and (obj.ncols != ncols):
                continue
            if record_size is not None:
                item = np.dtype(obj.collectDtype()).itemsize
                if isinstance(record_size, (set, frozenset, list, tuple)):
                    if item not in record_size:
                        continue
                elif item != record_size:
                    continue
            signature = tuple((key, par[1] if isinstance(par, tuple) and isinstance(par[1], int) else 1)
                              for key, par in obj.keys) + ((item,) if item is not None else ())
            tier = cls.layoutTier(kw)
            if (signature not in representatives) or (tier < representatives[signature][0]):
                representatives[signature] = (tier, kw)
        return [entry[1] for entry in representatives.values()]

    @classmethod
    def detectLayoutKwargs(cls, ncols=None, record_size=None):
        """ Resolve the layout parameters of a data source from its structure.

        Returns the unique matching kwargs combination. When several
        combinations match, the lowest plausibility tier wins and a
        UserWarning lists the suppressed alternatives; a same-tier collision
        or no match raises ValueError (never a silent guess).
        """
        matches = cls._layoutMatches(ncols=ncols, record_size=record_size)
        if not matches:
            raise ValueError('%s: no declared layout-parameter combination matches the structure '
                             '(ncols=%s, record_size=%s).' % (cls.__name__, ncols, record_size))
        min_tier = min(cls.layoutTier(m) for m in matches)
        best = [m for m in matches if cls.layoutTier(m) == min_tier]
        if len(best) > 1:
            cand = ', '.join('%s' % m for m in best)
            raise ValueError('%s: the structure does not uniquely determine the layout parameters '
                             '(same-plausibility candidates: %s; ncols=%s, record_size=%s).'
                             % (cls.__name__, cand, ncols, record_size))
        if min_tier < max(cls.layoutTier(m) for m in matches):
            suppressed = [m for m in matches if cls.layoutTier(m) > min_tier]
            warnings.warn('%s: layout detection resolved to the default-plausibility combination %s; '
                          'the structure could also match %s. If the data was produced with those '
                          'non-default parameters, pass them explicitly.'
                          % (cls.__name__, best[0], suppressed))
        return dict(best[0])

    # ------------------------------------------------------------------
    # Output-meta sidecar (generic) and concise path construction
    # ------------------------------------------------------------------

    #: sidecar format identifier and file suffix shared by all producers
    #: (producers may add their own extra keys; readers ignore unknown ones)
    META_FORMAT = 'output-meta/1'
    META_SUFFIX = '.meta'

    @classmethod
    def findLayoutMeta(cls, path):
        """ Locate the output-meta sidecar of a data file.

        Tries <stem>.meta for successively shorter stem prefixes of the file
        name: ``data.5.single`` -> ``data.5.meta``, ``data.meta``. Returns the
        found path or None. """
        import os
        path = str(path)
        directory = os.path.dirname(path) or '.'
        name = os.path.basename(path)
        if name.endswith('.npy'):
            name = name[:-len('.npy')]
        parts = name.split('.')
        for n in range(len(parts), 0, -1):
            candidate = os.path.join(directory, '.'.join(parts[:n]) + cls.META_SUFFIX)
            if os.path.isfile(candidate):
                return candidate
        return None

    @classmethod
    def readLayoutMeta(cls, fname):
        """ Parse an output-meta/1 sidecar into layout kwargs of this class.

        Only parameters declared in LAYOUT_PARAMS are returned, canonicalized
        to their declared values (token match); producer-specific keys are
        ignored (forward compatible). Raises ValueError for a wrong format id,
        malformed lines, or a declared parameter set to an unknown value. """
        meta = {}
        with open(fname) as fp:
            for line in fp:
                line = line.strip()
                if (not line) or line.startswith('#') or ('=' not in line):
                    continue
                key, value = (part.strip() for part in line.split('=', 1))
                meta[key] = value
        fmt = meta.get('format', '')
        if not fmt.startswith('output-meta/'):
            raise ValueError('%s is not an output-meta sidecar (format = %r)' % (fname, fmt))
        if fmt != 'output-meta/1':
            # the version suffix exists precisely for this: a newer format
            # revision must not be silently parsed with the v1 rules
            warnings.warn('%s uses sidecar format %r, but this reader implements '
                          'output-meta/1; parsing may be incomplete or wrong - '
                          'update the sdar tools.' % (fname, fmt))
        layout = {}
        for name, values in cls.LAYOUT_PARAMS.items():
            token = meta.get('layout.' + name)
            if token is None:
                continue
            # boolean parameters also accept the numeric aliases 0/1 (C
            # producers may print integers)
            tokens = {_metaValueToken(v): v for v in values}
            if any(isinstance(v, bool) for v in values):
                tokens.setdefault('0', False)
                tokens.setdefault('1', True)
            if token in tokens:
                layout[name] = tokens[token]
            else:
                raise ValueError('%s: layout.%s = %r is not among the declared values %s'
                                 % (fname, name, token, sorted(tokens)))
        # non-enumerable per-run layout parameters (arrays, name lists):
        # ALWAYS list-valued - empty token -> [], single token -> one
        # element, comma-separated -> split (all-numeric -> numpy array)
        for name in getattr(cls, 'LAYOUT_META_PARAMS', ()):
            token = meta.get('layout.' + name)
            if token is None:
                continue
            if token == '':
                layout[name] = []
                continue
            values = [_parseMetaToken(p.strip()) for p in token.split(',')]
            if all(isinstance(v, (int, float, np.floating)) and not isinstance(v, bool)
                   for v in values):
                layout[name] = np.array(values, dtype=np.float64)
            else:
                layout[name] = values
        # per-run count entries (e.g. layout.N_particle): not enumerable as
        # layout parameters, but consumers accept them as ordinary kwargs
        for key, token in meta.items():
            if not key.startswith('layout.') or key[7:] in cls.LAYOUT_PARAMS:
                continue
            if token in ('true', 'false'):
                layout[key[7:]] = (token == 'true')
            else:
                try:
                    layout[key[7:]] = int(token)
                except ValueError:
                    pass
        return layout

    def writeLayoutMeta(self, fname, producer, version=None, **extra):
        """ Write the output-meta/1 sidecar for this instance.

        Records producer/version plus one ``layout.<param>`` entry per declared
        LAYOUT_PARAMS parameter resolved on the instance (initargs, falling
        back to the declared default), plus caller-supplied extra entries
        (e.g. ``layout.N_particle = 2`` for per-run counts that cannot be
        enumerated as layout parameters). """
        lines = ['# output-meta/1: output schema tag',
                 'format = %s' % self.META_FORMAT,
                 'producer = %s' % producer]
        if version is not None:
            lines.append('version = %s' % version)
        initargs = getattr(self, 'initargs', {}) or {}
        for name, values in self.LAYOUT_PARAMS.items():
            value = initargs.get(name, values[0])
            lines.append('layout.%s = %s' % (name, _metaValueToken(value)))
        for name in getattr(self, 'LAYOUT_META_PARAMS', ()):
            if name in initargs:
                lines.append('layout.%s = %s' % (name, _metaValueToken(initargs[name])))
        for key, value in extra.items():
            lines.append('%s = %s' % (key, value))
        with open(fname, 'w') as fp:
            fp.write('\n'.join(lines) + '\n')

    def readAutoFile(self, path):
        """ Generic auto-read dispatch used by the concise path constructor:
        ``.npy`` -> ``load()``; ASCII text -> ``loadtxt()`` skipping a leading
        non-numeric title line when present (SDAR ASCII outputs carry
        printColumnTitleAscii headers); binary -> ``fromfile()`` at offset 0.
        Subclasses whose files carry different headers override this. """
        path = str(path)
        if path.endswith('.npy'):
            self.load(path)
            return self
        if detectAsciiFile(path):
            with open(path) as fp:
                first = fp.readline().split()
            self.loadtxt(path, skiprows=1 if (first and not _isNumericToken(first[0])) else 0)
            return self
        self.fromfile(path)
        return self

    @classmethod
    def resolvePathInput(cls, _dat, kwargs):
        """ Constructor hook: accept a file path in place of the data array.

        Layout kwargs are recovered sidecar-first (findLayoutMeta +
        readLayoutMeta; explicit kwargs win; only non-default declared values
        and per-run count entries are merged, preserving absence semantics).
        Without a sidecar, ASCII tables fall back to detectLayoutKwargs on the
        first numeric row's column count; a detection failure is passed to
        _onLayoutDetectionFailure (default: warn and keep the given kwargs).
        Binary files without a sidecar keep the given kwargs - subclasses
        override with format-specific structure sniffing where possible.

        The constructor keyword ``meta`` is consumed here and never reaches
        the reader: False/"none" disables the sidecar, a string is an explicit
        sidecar path (for files copied away from their run directory), a dict
        is ready layout kwargs (no detection, no warnings).

        Returns (dat_or_None, kwargs, path_or_None); the caller reads the path
        via readAutoFile after construction.
        """
        import os
        if not isinstance(_dat, (str, bytes, os.PathLike)):
            return _dat, kwargs, None
        path = str(_dat)
        if not os.path.isfile(path):
            return _dat, kwargs, None

        meta_arg = kwargs.pop('meta', 'auto')
        if isinstance(meta_arg, dict):
            for key, value in meta_arg.items():
                kwargs.setdefault(key, value)
            return None, kwargs, path

        detected = None
        if (meta_arg is not False) and (meta_arg != 'none'):
            if (meta_arg is not None) and (meta_arg != 'auto'):
                meta_file = str(meta_arg)
                if not os.path.isfile(meta_file):
                    raise ValueError('meta sidecar not found: %s' % meta_file)
            else:
                meta_file = cls.findLayoutMeta(path)
            if meta_file is not None:
                try:
                    layout = cls.readLayoutMeta(meta_file)
                except ValueError:
                    # an unreadable sidecar (unknown format id / corrupt lines)
                    # is not fatal for the auto walk: fall through to structure
                    # detection below
                    layout = {}
                if layout:
                    detected = {name: value for name, value in layout.items()
                                if name in getattr(cls, 'LAYOUT_META_PARAMS', ())
                                or cls.LAYOUT_PARAMS.get(name) is None
                                or value != cls.LAYOUT_PARAMS[name][0]}
                    # per-run layout parameters absent from the sidecar fall
                    # back to defaults: warn even when every enumerable value
                    # equals its default (detected empty), because a same-shape
                    # default (e.g. an equally long mass-fraction array) would
                    # read successfully but MISLABEL the data
                    missing_meta = [n for n in getattr(cls, 'LAYOUT_META_PARAMS', ())
                                    if (n not in layout) and (n not in kwargs)]
                    if missing_meta:
                        warnings.warn('%s: the sidecar %s does not carry the per-run layout '
                                      'parameter(s) %s; using defaults. If the producing run used '
                                      'non-default values, pass them explicitly - same-shaped values '
                                      'read successfully but mislabel the data.'
                                      % (cls.__name__, meta_file, ', '.join(missing_meta)))
                    if detected:
                        for name, value in detected.items():
                            kwargs.setdefault(name, value)
                        return None, kwargs, path
                # a layout-empty sidecar (producer dialect without layout.*
                # keys) likewise falls through to structure detection

            if meta_file is None:
                # no sidecar found at all: per-run layout parameters fall back
                # to defaults with no evidence
                missing_meta = [n for n in getattr(cls, 'LAYOUT_META_PARAMS', ())
                                if n not in kwargs]
                if missing_meta:
                    warnings.warn('%s: no sidecar found next to %s; the per-run layout '
                                  'parameter(s) %s use defaults. If the producing run used '
                                  'non-default values, pass them explicitly - same-shaped '
                                  'values read successfully but mislabel the data.'
                                  % (cls.__name__, path, ', '.join(missing_meta)))

        if cls.LAYOUT_PARAMS and detectAsciiFile(path):
            with open(path) as fp:
                for line in fp:
                    items = line.split()
                    if items and all(_isNumericToken(t) for t in items):
                        try:
                            for name, value in cls.detectLayoutKwargs(ncols=len(items)).items():
                                kwargs.setdefault(name, value)
                        except ValueError as error:
                            cls._onLayoutDetectionFailure(path, kwargs, error)
                        break
        return None, kwargs, path

    @classmethod
    def _onLayoutDetectionFailure(cls, path, kwargs, error):
        """ Hook called when structure detection fails on a path given to the
        concise constructor. Default: warn and construct with the given
        kwargs (the read then surfaces the precise error if the layout is
        wrong). Subclasses override for stricter policies (e.g. raising when
        a silent misparse is possible). """
        warnings.warn('Cannot auto-detect the layout parameters of %s (%s); constructing with '
                      'the given/default keyword arguments. Pass layout keyword arguments '
                      'explicitly if the read fails.' % (path, error))
        return kwargs

    @classmethod
    def autoFillKwargs(cls, sample_path, kwargs=None, verbose=True, label=None):
        """ Fill missing layout kwargs of a CLI tool from a sample data file.

        Thin wrapper around resolvePathInput (detection without reading);
        keys already present (explicitly given) are never overridden.
        Returns the updated kwargs dict. """
        kwargs = {} if kwargs is None else kwargs
        before = set(kwargs.keys())
        cls.resolvePathInput(sample_path, kwargs)
        if verbose:
            filled = [k for k in kwargs if k not in before]
            if filled:
                print('[%s] output schema auto-detected: %s'
                      % (label or cls.__name__, ', '.join('%s=%s' % (k, kwargs[k]) for k in filled)))
        return kwargs

    def collectDtype(self):
        """ Collect dtype from keys iteratively for reading BINARY format
        For member with type of DictNpArrayMix, use column name with the prefix of member name + '.'
        """
        dt=[]
        for key, parameter in self.keys:
            if (type(parameter) == type):
                if (issubclass(parameter, DictNpArrayMix)):
                    dt_sub = self.__dict__[key].collectDtype()
                    for item in dt_sub:
                        dt.append((key+'.'+item[0], item[1]))
                else:
                    dt.append((key, parameter))
            elif (type(parameter) == tuple):
                if (type(parameter[0]) == type) & (type(parameter[1]) == int):
                    dt.append((key, parameter))
                elif (type(parameter[0]) == type) & (type(parameter[1])==dict):
                    if(issubclass(parameter[0], DictNpArrayMix)):
                        dt_sub = self.__dict__[key].collectDtype()
                        for item in dt_sub:
                            dt.append((key+'.'+item[0], item[1]))
                    else:
                        dt.append((key, parameter[0]))
                else:
                    raise ValueError('Initial fail, unknown key type ',parameter[0],' and column count ', parameter[1] )
            else:
                raise ValueError('Initial fail, unknown key parameter, should be DictNpArrayMix type name or value of int, given ',parameter)
        return dt

    def readArrayWithName(self, _dat, _prefix='', **kwargs):
        """ Read class member data from a numpy.ndarray with names
        Parameters
        ----------
        _dat: numpy.ndarray 
            Read array with names of columns (key/member name of class)
        _prefix: string ('')
            The prefix add in front of the name of columns to read. This is used when the current class instance is a sub member (member name is consistent with prefix)
        kwaygs: dict ()
            keyword arguments
        """
        icol = int(0)
        self.size = int(0)
        for key, parameter in self.keys:
            if (type(parameter) == type):
                if (issubclass(parameter, DictNpArrayMix)):
                    self.__dict__[key].readArrayWithName(_dat, _prefix+key+'.', **kwargs)
                    icol += self.__dict__[key].ncols
                    self.size += self.__dict__[key].size*self.__dict__[key].ncols
                else:
                    self.__dict__[key] = _dat[_prefix+key]
                    icol += 1
                    self.size += self.__dict__[key].size
            elif (type(parameter) == tuple):
                if (type(parameter[0]) == type) & (type(parameter[1]) == int):
                    self.__dict__[key] = _dat[_prefix+key]
                    icol += parameter[1]
                    self.size += self.__dict__[key].size
                elif (type(parameter[0]) == type) & (type(parameter[1])==dict):
                    if(issubclass(parameter[0], DictNpArrayMix)):
                        self.__dict__[key].readArrayWithName(_dat, _prefix+key+'.', **kwargs,**parameter[1])
                        icol += self.__dict__[key].ncols
                        self.size += self.__dict__[key].size*self.__dict__[key].ncols
                    else:
                        self.__dict__[key] = _dat[_prefix+key]
                        icol += 1
                        self.size += self.__dict__[key].size
                else:
                    raise ValueError('Initial fail, unknown key type ',parameter[0],' and column count ', parameter[1] )
            else:
                raise ValueError('Initial fail, unknown key parameter, should be DictNpArrayMix type name or value of int, given ',parameter)
        self.size = int(self.size/icol)
        if (self.size != _dat.size):
            raise ValueError('Reading error, final counted size ',self.size,' is not consistent with reading ndarray shape',_dat.size)
        if (self.ncols != icol):
            raise ValueError('Column number inconsistence, self ncols ',self.ncols,' key ncols ', icol)

    def fromfile(self, fname, **kwargs):
        """ Load class member data from a file using BINARY format
        Use numpy.fromfile to read data, the dtype is defined by keys (members)
        Notice if the first line is header, offset counts in byte should be used

        Parameters
        ----------
        fname: string of filename or file handler
        kwargs: dict
            keyword arguments for numpy.fromfile, notice dtype is already defined, do not provide that
            strict_mismatch: bool (True)
                if True (default), raise ValueError when the file byte length is not aligned with the dtype itemsize
                (schema mismatch or truncation); if False, only warn and read the complete records
            format: string ('auto')
                physical format handling (only effective without `sep`): 'auto' (default) sniffs the first
                bytes and dispatches an ASCII text table to loadtxt() (with a UserWarning pointing at the
                right reader); 'binary' skips the sniffing and reads as binary; 'ascii' dispatches to
                loadtxt() without sniffing and without warning.
                The dispatch is a pure loadtxt(**kwargs) passthrough: no keyword translation happens,
                so ASCII files with a header line still need the caller to pass skiprows=1 (a wrong
                column count then fails loudly inside loadtxt instead of returning garbage records)
        """
        dt = np.dtype(self.collectDtype())

        # For binary mode (default), validate whether the file byte length aligns with one record size.
        # This catches truncated/corrupted files before numpy silently returns a smaller array.
        sep = kwargs.pop('sep', '')
        strict_mismatch = kwargs.pop('strict_mismatch', True)
        data_format = kwargs.pop('format', 'auto')
        if (data_format not in ('auto', 'binary', 'ascii')):
            raise ValueError("format must be one of 'auto', 'binary', 'ascii', given '%s'" % data_format)
        if sep == '':
            # Sniff BEFORE the alignment/strict_mismatch logic below: an ASCII text
            # file must never be misparsed as binary records, even when the caller
            # passes strict_mismatch=False (the tolerance flag must only relax byte
            # alignment for real binary files, not mask a wrong reader choice).
            detected_text = False
            if (data_format == 'auto'):
                if detectAsciiFile(fname):
                    data_format = 'ascii'
                    detected_text = True
            if (data_format == 'ascii'):
                binary_only_kwargs = [k for k in ('offset', 'count') if k in kwargs]
                if (len(binary_only_kwargs) > 0):
                    raise ValueError('Reading %s: the file appears to be an ASCII text table, but fromfile() (binary reader) was called with binary-only keyword argument(s): %s. Use loadtxt() instead (e.g. loadtxt(..., skiprows=1) when the file has a one-line header), or pass format="binary" to force binary parsing.' % (type(self).__name__, ', '.join(binary_only_kwargs)))
                if detected_text:
                    warnings.warn('Reading %s: the file appears to be an ASCII text table; fromfile() dispatches to loadtxt(). Call loadtxt() directly, or pass format="ascii"/"binary", to silence this warning.' % type(self).__name__)
                return self.loadtxt(fname, **kwargs)
            offset = int(kwargs.get('offset', 0))
            if (offset < 0):
                raise ValueError('offset must be >= 0, given %d' % offset)

            count = int(kwargs.get('count', -1))
            if (count < -1):
                raise ValueError('count must be >= -1, given %d' % count)

            file_size = None
            if isinstance(fname, (str, bytes)):
                import os
                file_size = os.path.getsize(fname)
            elif hasattr(fname, 'fileno'):
                import os
                file_size = os.fstat(fname.fileno()).st_size

            if file_size is not None:
                if (offset > file_size):
                    raise ValueError('offset (%d) is larger than file size (%d)' % (offset, file_size))

                data_nbytes = file_size - offset
                itemsize = dt.itemsize
                remaining = data_nbytes % itemsize
                if (remaining != 0):
                    msg = 'Reading %s: binary file size (%d bytes after offset) is not aligned with dtype itemsize (%d bytes), remaining (%d bytes). The dtype definition mismatches the data format: check the reader keyword arguments against the producing solver; or the file is truncated. To read the complete records of a padded/truncated file on purpose, pass strict_mismatch=False. Reader keyword arguments: %s' % (type(self).__name__, data_nbytes, itemsize, remaining, self.initargs)
                    if strict_mismatch:
                        raise ValueError(msg)
                    warnings.warn(msg)

                n_item_avail = data_nbytes // itemsize
                if (count >= 0) and (count > n_item_avail):
                    raise ValueError('Requested count (%d) exceeds available records (%d) after applying offset.' % (count, n_item_avail))

        dat_int = np.fromfile(fname, dtype=dt, sep=sep, **kwargs)
        self.readArrayWithName(dat_int, '', **kwargs)

    def tofile(self, fname, **kwargs):
        """ Write class member data to a file using numpy.save
        Use numpy.save to write data, the dtype is defined by keys (members)

        Parameters
        ----------
        fname: string of filename or file handler
        kwargs: dict
            keyword arguments for numpy.save, notice dtype is already defined, do not provide that
        """
        dat_out= self.getherDataToArray()
        dat_out.tofile(fname, **kwargs)

    def load(self, fname, **kwargs):
        """ Load class member data from a file
        Use numpy.load to read data and then use readArrayWithName

        Parameters
        ----------
        fname: string of filename or file handler
        kwargs: dict
            keyword arguments for numpy.loadtxt
        """
        dat_int = np.load(fname, **kwargs)
        self.readArrayWithName(dat_int, '')

    def save(self, fname, **kwargs):
        """ Write class member data to a file using numpy.save
        Use numpy.save to write data, the dtype is defined by keys (members)

        Parameters
        ----------
        fname: string of filename or file handler
        kwargs: dict
            keyword arguments for numpy.save, notice dtype is already defined, do not provide that
        """
        dat_out = self.getherDataToArray()
        np.save(fname, dat_out, **kwargs)
   
    def printSize(self):
        """ print size of each member
        Print the shape of each members, used for testing whether the members have consistent size
        """
        for key_type in self.keys:
            key = key_type[0]
            member = self.__dict__[key]
            if (type(member)==np.ndarray):
                print(key,member.shape)
            elif (issubclass(type(member), DictNpArrayMix)):
                member.printSize()

    def resize(self, N):
        """ resize N elements recursively using numpy.resize
        """
        for key_type in self.keys:
            key = key_type[0]
            member = self.__dict__[key]
            if (type(member)==np.ndarray):
                shape = (N,)+member.shape[1:]
                self.__dict__[key] = np.resize(member, shape)
            elif (issubclass(type(member), DictNpArrayMix)):
                self.__dict__[key].resize(N)
        self.size = int(N)

    def setHost(self, _host):
        if (issubclass(type(_host), DictNpArrayMix)):
            self.host = _host
        else:
            raise ValueError('host type must be DictNpArrayMix, given type: ', type(_host))
    
    def updateHostNcols(self, _diff_ncols):
        if (self.host!=None):
            if (issubclass(type(self.host), DictNpArrayMix)):
                self.host.ncols += _diff_ncols
                self.host.updateHostNcols(_diff_ncols)
            else:
                raise ValueError('host type is not DictNpArrayMix: ', type(self.host))
        
def join(*_dat):
    """ Join multiple data to one
    For a list of data with the same type of inherited DictNpArrayNix, this function join all data to one 
    
    Parameters
    ----------
    *_dat: inherited DictNpArrayNix
        a group of data to join

    return: new joined data
    """
    type0 = type(_dat[0])
    for idat in _dat:
        if (type(idat) != type0):
            raise ValueError('Initial fail, date type not consistent, type [0] is ',type0,' given ',type(idat))
    new_dat = type0(**_dat[0].initargs)
    for key, item in _dat[0].__dict__.items():
        if (key=='host'): continue
        if (type(item) == np.ndarray):
            new_dat.__dict__[key] = np.concatenate(tuple(map(lambda x:x.__dict__[key], _dat)))
        elif(issubclass(type(item), DictNpArrayMix)):
            new_dat.__dict__[key] = join(*tuple(map(lambda x:x.__dict__[key], _dat)))
            new_dat.__dict__[key].setHost(new_dat)
        else:
            new_dat.__dict__[key] = _dat[0].__dict__[key]
    new_dat.size = np.sum(tuple(map(lambda x:x.size, _dat)))
    return new_dat

def enablePathInit(cls):
    """ Class decorator: accept a data file path as the first constructor
    argument (``Reader(path)``), auto-resolving the layout parameters
    (sidecar first, declared-value structure detection as fallback; explicit
    keyword arguments always win) and auto-reading the file with the generic
    format dispatch ``readAutoFile``. Works for any DictNpArrayMix subclass
    whose first positional argument is the data slot; combine with
    LAYOUT_PARAMS declarations so the layout is recovered automatically. """
    import functools
    orig_init = cls.__init__

    @functools.wraps(orig_init)
    def __init__(self, _dat=None, *args, **kwargs):
        _dat, kwargs, autopath = cls.resolvePathInput(_dat, kwargs)
        orig_init(self, _dat, *args, **kwargs)
        if autopath is not None:
            self.readAutoFile(autopath)

    cls.__init__ = __init__
    return cls
