"""Local, opt-in HSC account setup. No network or project configuration files."""
import ctypes as C
import json
import sys
import getpass

SERVICE=b'org.chronos-m.hsc-ssp.pdr3'
ACCOUNT=b'Chronos-M HSC'
MISSING=-25300
def backend():
    sec=C.CDLL('/System/Library/Frameworks/Security.framework/Security')
    cf=C.CDLL('/System/Library/Frameworks/CoreFoundation.framework/CoreFoundation')
    ptr,num,buf=C.c_void_p,C.c_uint32,C.c_char_p
    identity=[ptr,num,buf,num,buf]
    sec.SecKeychainFindGenericPassword.argtypes=identity+[C.POINTER(num),C.POINTER(ptr),C.POINTER(ptr)]
    sec.SecKeychainAddGenericPassword.argtypes=identity+[num,buf,C.POINTER(ptr)]
    sec.SecKeychainItemModifyAttributesAndData.argtypes=[ptr,ptr,num,buf]
    sec.SecKeychainItemDelete.argtypes=[ptr]
    sec.SecKeychainItemFreeContent.argtypes=[ptr,ptr]
    cf.CFRelease.argtypes=[ptr]
    cf.CFRelease.restype=None
    return sec,cf

def access(action,credentials=None):
    if action not in ('save','read','forget'):raise ValueError('Unknown action')
    sec,cf=backend()
    key=(None,len(SERVICE),SERVICE,len(ACCOUNT),ACCOUNT)
    length,data,item=C.c_uint32(),C.c_void_p(),C.c_void_p()
    def ok(code):
        if code:raise OSError('Keychain error. System status '+str(code))
    try:
        args=(C.byref(length),C.byref(data)) if action=='read' else (None,None)
        code=sec.SecKeychainFindGenericPassword(*key,*args,C.byref(item))
        if code!=MISSING:ok(code)
        if action=='save':
            user,pwd=credentials
            if not user or not pwd:raise ValueError('Username and password are required')
            blob=json.dumps([user,pwd]).encode('utf-8')
            if code==MISSING:ok(sec.SecKeychainAddGenericPassword(*key,len(blob),blob,None))
            else:ok(sec.SecKeychainItemModifyAttributesAndData(item,None,len(blob),blob))
        elif code!=MISSING:
            if action=='forget':ok(sec.SecKeychainItemDelete(item))
            else:
                user,pwd=json.loads(C.string_at(data,length.value))
                if not all(isinstance(v,str) and v for v in (user,pwd)):raise ValueError('Invalid Keychain entry')
                return user,pwd
    finally:
        if data.value:sec.SecKeychainItemFreeContent(None,data)
        if item.value:cf.CFRelease(item)

def setup():
    if not sys.stdin.isatty():return
    print('Chronos-M · HSC account settings (local macOS Keychain only. No network access or downloads)')
    print('Select HSC and start a run to use this account. macOS may ask for Keychain access.')
    choice=input('1 Save or update account    2 Remove saved account    Press Enter to exit   ').strip()
    if choice=='1':
        user=input('HSC username ').strip()
        if not user:return
        pwd=getpass.getpass('HSC password (hidden) ')
        if not pwd:return
        if pwd!=getpass.getpass('Re-enter password '):
            print('Passwords differ. Nothing saved.')
            return
        access('save',(user,pwd))
        print('Saved to Keychain. Credentials will be checked on the next HSC request.')
    elif choice=='2' and input('Remove the saved HSC Account?[y/N] ').lower()=='y':
        access('forget')
        print('The saved HSC account was removed.')

if __name__=='__main__':
    try:setup()
    except (KeyboardInterrupt,EOFError):print('Canceled.')
    except OSError as exc:print('Keychain unavailable.',exc)
    except Exception:print('Could not finish. Check the local Keychain.')
