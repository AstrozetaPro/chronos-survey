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
    if action not in ('save','read','forget'):raise ValueError('未知操作')
    sec,cf=backend()
    key=(None,len(SERVICE),SERVICE,len(ACCOUNT),ACCOUNT)
    length,data,item=C.c_uint32(),C.c_void_p(),C.c_void_p()
    def ok(code):
        if code:raise OSError('钥匙串操作失败，系统状态码 '+str(code))
    try:
        args=(C.byref(length),C.byref(data)) if action=='read' else (None,None)
        code=sec.SecKeychainFindGenericPassword(*key,*args,C.byref(item))
        if code!=MISSING:ok(code)
        if action=='save':
            user,pwd=credentials
            if not user or not pwd:raise ValueError('账号与密码不能为空')
            blob=json.dumps([user,pwd]).encode('utf-8')
            if code==MISSING:ok(sec.SecKeychainAddGenericPassword(*key,len(blob),blob,None))
            else:ok(sec.SecKeychainItemModifyAttributesAndData(item,None,len(blob),blob))
        elif code!=MISSING:
            if action=='forget':ok(sec.SecKeychainItemDelete(item))
            else:
                user,pwd=json.loads(C.string_at(data,length.value))
                if not all(isinstance(v,str) and v for v in (user,pwd)):raise ValueError('钥匙串内容无效')
                return user,pwd
    finally:
        if data.value:sec.SecKeychainItemFreeContent(None,data)
        if item.value:cf.CFRelease(item)

def setup():
    if not sys.stdin.isatty():return
    print('Chronos-M · HSC 账号管理（仅操作本机 macOS 钥匙串，不联网、不启动下载）')
    print('以后勾选 HSC 并启动，确认天区后会使用此账号。系统可能会询问是否允许访问钥匙串。')
    choice=input('1 保存或更新账号    2 移除已存账号    回车退出   ').strip()
    if choice=='1':
        user=input('HSC 用户名 ').strip()
        if not user:return
        pwd=getpass.getpass('HSC 密码（输入时不显示） ')
        if not pwd:return
        if pwd!=getpass.getpass('请再次输入密码 '):
            print('两次输入不同，未保存。')
            return
        access('save',(user,pwd))
        print('已存入本机钥匙串。账号有效性会在下次请求 HSC 时验证。')
    elif choice=='2' and input('确认移除本程序保存的 HSC 账号？[y/N] ').lower()=='y':
        access('forget')
        print('本程序的 HSC 账号已清除。')

if __name__=='__main__':
    try:setup()
    except (KeyboardInterrupt,EOFError):print('已取消。')
    except OSError as exc:print('无法操作钥匙串。',exc)
    except Exception:print('操作未完成，请检查本机钥匙串。')
