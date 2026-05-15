
import streamlit as st
import math, json
from pathlib import Path
from datetime import datetime
import requests
import pandas as pd
import plotly.graph_objects as go

try:
    from CoolProp.CoolProp import PropsSI
    COOLPROP_OK = True
except ImportError:
    COOLPROP_OK = False

st.set_page_config(page_title="HVAC Predictive Diagnostics v8", page_icon="🔬", layout="wide")
st.markdown('## 🔬 HVAC Predictive Diagnostics v8')
st.caption('Version check: v8-m1-minimal')

HISTORY_FILE = "history.json"
CP = 4.186
RHO = 1000.0

PRESETS = {
    "Pequena": {"tie":12.0,"toe":8.0,"tic":30.0,"toc":34.0,"pel":45.0,"aux":5.0,"p1":4.5,"T1":12.0,"p2":18.0,"T2":85.0,"p3":17.5,"T3":38.0,"eta_is":0.72},
    "Mediana": {"tie":12.0,"toe":7.0,"tic":30.0,"toc":35.0,"pel":90.0,"aux":5.0,"p1":4.8,"T1":13.0,"p2":19.0,"T2":88.0,"p3":18.5,"T3":39.0,"eta_is":0.74},
    "Grande": {"tie":13.0,"toe":7.0,"tic":31.0,"toc":36.0,"pel":180.0,"aux":10.0,"p1":5.0,"T1":14.0,"p2":20.0,"T2":90.0,"p3":19.5,"T3":40.0,"eta_is":0.76},
}
REF_TABLES = {
    "R134a": {"h_liq": lambda T: 200+1.40*T, "h_vap": lambda T: 392+0.45*T, "cp_v": 0.92, "cp_l": 1.46},
    "R410A": {"h_liq": lambda T: 200+1.55*T, "h_vap": lambda T: 420+0.50*T, "cp_v": 1.05, "cp_l": 1.55},
    "R32": {"h_liq": lambda T: 200+1.45*T, "h_vap": lambda T: 500+0.55*T, "cp_v": 1.10, "cp_l": 1.50},
    "R407C": {"h_liq": lambda T: 200+1.42*T, "h_vap": lambda T: 410+0.48*T, "cp_v": 0.98, "cp_l": 1.48},
    "R22": {"h_liq": lambda T: 200+1.20*T, "h_vap": lambda T: 400+0.46*T, "cp_v": 0.85, "cp_l": 1.26},
    "R290": {"h_liq": lambda T: 200+2.30*T, "h_vap": lambda T: 530+0.50*T, "cp_v": 1.68, "cp_l": 2.30},
}
T_SAT = {
    "R134a": lambda p: -42.8+27.5*math.log(max(p,0.01)),
    "R410A": lambda p: -55.0+24.0*math.log(max(p,0.01)),
    "R32": lambda p: -52.0+25.0*math.log(max(p,0.01)),
    "R407C": lambda p: -50.0+26.0*math.log(max(p,0.01)),
    "R22": lambda p: -45.0+27.0*math.log(max(p,0.01)),
    "R290": lambda p: -45.0+26.0*math.log(max(p,0.01)),
}

for k,v in {'size':'Pequena','fuente':'Manual','metodo':'Método 1 - Agua/Aire','ref':'R410A'}.items():
    st.session_state.setdefault(k, v)
for k,v in PRESETS[st.session_state['size']].items():
    st.session_state.setdefault(k, v)


def load_history():
    if Path(HISTORY_FILE).exists():
        with open(HISTORY_FILE) as f: return json.load(f)
    return []

def save_history(r):
    data = load_history(); data.append(r); data = data[-500:]
    with open(HISTORY_FILE,'w') as f: json.dump(data,f)

def q_kw(flow,dt):
    return RHO*CP*(flow/3600.0)*dt/1000.0

def get_enthalpies(ref,p1,T1,p2,T2,p3,T3,eta_is):
    tab=REF_TABLES.get(ref, REF_TABLES['R134a'])
    tsat=T_SAT.get(ref, T_SAT['R134a'])
    if COOLPROP_OK:
        try:
            rname='Propane' if ref=='R290' else ref
            h1=PropsSI('H','P',p1*1e5,'T',T1+273.15,rname)/1000
            h2r=PropsSI('H','P',p2*1e5,'T',T2+273.15,rname)/1000
            h3=PropsSI('H','P',p3*1e5,'T',T3+273.15,rname)/1000
            s1=PropsSI('S','P',p1*1e5,'T',T1+273.15,rname)/1000
            h2s=PropsSI('H','P',p2*1e5,'S',s1*1000,rname)/1000
            T_evap_sat=PropsSI('T','P',p1*1e5,'Q',1,rname)-273.15
            T_cond_sat=PropsSI('T','P',p3*1e5,'Q',0,rname)-273.15
            return h1,h2r,h3,h2s,T_evap_sat,T_cond_sat,'CoolProp'
        except:
            pass
    T_evap_sat=tsat(p1); T_cond_sat=tsat(p3)
    h1=tab['h_vap'](T_evap_sat)+tab['cp_v']*max(T1-T_evap_sat,0)
    h3=tab['h_liq'](T_cond_sat)-tab['cp_l']*max(T_cond_sat-T3,0)
    dh_is=(h1-tab['h_liq'](T_evap_sat))*0.35*(p2/p1-1)
    h2s=h1+dh_is; h2r=h1+dh_is/eta_is
    return h1,h2r,h3,h2s,T_evap_sat,T_cond_sat,'Tablas aprox.'

def diag_m1_basic(dt_e, dt_c, T_L, T_H, cop_r, cop_hp, cop_cr, cop_chp, has_flow):
    diags=[]
    dt_cycle = T_H - T_L
    eta_R = cop_r/cop_cr*100 if cop_cr > 0 else 0
    if has_flow:
        if eta_R >= 55: diags.append(('ok','COP chiller CORRECTO',f'COP={cop_r:.2f}, η={eta_R:.1f}% del Carnot.','Global'))
        elif eta_R >= 35: diags.append(('warn','COP chiller REDUCIDO',f'COP={cop_r:.2f}, η={eta_R:.1f}%. Revisar mantenimiento.','Global'))
        else: diags.append(('bad','COP chiller MUY BAJO',f'COP={cop_r:.2f}, η={eta_R:.1f}%.','Global'))
    else:
        diags.append(('warn','Modo sin caudalímetros',f'Usa solo tendencia relativa.','Global'))
    if 2 <= dt_e <= 8: diags.append(('ok', f'DeltaT evap OK: {dt_e:.1f} C', 'Rango típico en agua helada.','Evaporador'))
    elif dt_e > 8: diags.append(('warn', f'DeltaT evap ALTO: {dt_e:.1f} C', 'Posible caudal bajo o fouling.','Evaporador'))
    else: diags.append(('warn', f'DeltaT evap BAJO: {dt_e:.1f} C', 'Posible caudal alto o carga parcial.','Evaporador'))
    if 2 <= dt_c <= 8: diags.append(('ok', f'DeltaT cond OK: {dt_c:.1f} C', 'Rango típico en condensación.','Condensador'))
    elif dt_c > 8: diags.append(('warn', f'DeltaT cond ALTO: {dt_c:.1f} C', 'Posible fouling o agua caliente.','Condensador'))
    else: diags.append(('warn', f'DeltaT cond BAJO: {dt_c:.1f} C', 'Posible caudal alto o carga baja.','Condensador'))
    if 12 <= dt_cycle <= 35: diags.append(('ok', f'DeltaT ciclo OK: {dt_cycle:.1f} C', 'Separación térmica normal.','Ciclo'))
    elif dt_cycle > 35: diags.append(('warn', f'DeltaT ciclo ALTO: {dt_cycle:.1f} C', 'Compresor muy exigido.','Ciclo'))
    else: diags.append(('warn', f'DeltaT ciclo BAJO: {dt_cycle:.1f} C', 'Condiciones suaves o parciales.','Ciclo'))
    return diags, eta_R

def diag_m1_pressure(p_s=None, p_d=None, t_s=None, t_d=None, p_co=None):
    diags=[]
    if p_s is not None and p_d is not None and p_s > 0:
        PR = p_d / p_s
        if 2.5 <= PR <= 5.0: diags.append(('ok', f'PR NORMAL: {PR:.2f}', 'Relación de compresión normal.', 'Compresor'))
        elif PR > 5.0: diags.append(('warn' if PR <= 7 else 'bad', f'PR ALTA: {PR:.2f}', 'Alta exigencia o condensación elevada.', 'Compresor/Condensador'))
        else: diags.append(('warn', f'PR BAJA: {PR:.2f}', 'Carga parcial o condiciones suaves.', 'Compresor'))
    if t_s is not None and p_s is not None:
        diags.append(('ok', f'T succión: {t_s:.1f} C', 'Dato de apoyo para diagnóstico.', 'Evaporador'))
    if t_d is not None:
        diags.append(('ok' if 60 <= t_d <= 100 else 'warn', f'T descarga: {t_d:.1f} C', 'Temperatura del compresor.', 'Compresor'))
    if p_co is not None:
        diags.append(('ok', f'p salida cond: {p_co:.1f} bar', 'Dato opcional de alta.', 'Condensador'))
    return diags

def diag_m2(T_evap_sat,T_cond_sat,T1,T2,T3,p1,p2,h1,h2r,h3,h2s,eta_is,cop_r,cop_cr):
    SH=T1-T_evap_sat; SC=T_cond_sat-T3; PR=p2/p1; eta_rel=cop_r/cop_cr*100 if cop_cr>0 else 0
    diags=[]
    if eta_rel>=55: diags.append(('ok','COP ciclo CORRECTO',f'η={eta_rel:.1f}% del Carnot.','Global'))
    elif eta_rel>=35: diags.append(('warn','COP ciclo REDUCIDO',f'η={eta_rel:.1f}%.','Global'))
    else: diags.append(('bad','COP ciclo MUY BAJO',f'η={eta_rel:.1f}%.','Global'))
    if 4<=SH<=10: diags.append(('ok',f'SH NORMAL: {SH:.1f} C','Válvula correcta.','Válvula/Evap'))
    elif SH>10: diags.append(('warn' if SH<=20 else 'bad',f'SH ALTO: {SH:.1f} C','Válvula cerrada o carga baja.','Válvula/Evap'))
    else: diags.append(('bad',f'SH BAJO: {SH:.1f} C','Riesgo de retorno de líquido.','Válvula/Compresor'))
    if 3<=SC<=8: diags.append(('ok',f'SC NORMAL: {SC:.1f} C','Condensador y carga correctos.','Condensador'))
    elif SC<3: diags.append(('warn' if SC>=0 else 'bad',f'SC BAJO: {SC:.1f} C','Carga insuficiente o condensación alta.','Condensador/Ref'))
    else: diags.append(('warn',f'SC ALTO: {SC:.1f} C','Posible exceso de carga.','Condensador'))
    if eta_is>=0.70: diags.append(('ok', f'Compresor EFICIENTE: {eta_is*100:.0f} %', 'Buen estado mecánico.', 'Compresor'))
    elif eta_is>=0.55: diags.append(('warn', f'Compresor DEGRADADO: {eta_is*100:.0f} %', 'Posible desgaste.', 'Compresor'))
    else: diags.append(('bad', f'Compresor EN MAL ESTADO: {eta_is*100:.0f} %', 'Probable avería interna.', 'Compresor'))
    if 2.5<=PR<=5.0: diags.append(('ok', f'PR NORMAL: {PR:.2f}', 'Rango típico.', 'Ciclo'))
    elif PR>5.0: diags.append(('warn' if PR<=7 else 'bad', f'PR ALTA: {PR:.2f}', 'Condensador sucio o setpoints malos.', 'Condensador'))
    else: diags.append(('warn', f'PR BAJA: {PR:.2f}', 'Carga parcial o exceso de refrigerante.', 'Ciclo'))
    if 60<=T2<=100: diags.append(('ok', f'T descarga NORMAL: {T2:.1f} C', 'Dentro de rango habitual.', 'Compresor'))
    elif T2>100: diags.append(('bad', f'T descarga MUY ALTA: {T2:.1f} C', 'Riesgo de daño.', 'Compresor'))
    else: diags.append(('warn', f'T descarga BAJA: {T2:.1f} C', 'Puede indicar carga parcial.', 'Compresor'))
    return diags, SH, SC, PR, eta_rel

def render_diags(diags):
    for lvl,tit,det,comp in diags:
        (st.success if lvl=='ok' else st.warning if lvl=='warn' else st.error)(f'[{comp}] {tit} — {det}')

def render_history(method):
    data=[r for r in load_history() if r.get('method')==method]
    if not data:
        st.info('Sin histórico todavía.')
        return
    df=pd.DataFrame(data); df['ts']=pd.to_datetime(df['ts'])
    fig=go.Figure()
    for col,color in [('cop_real','#1f77b4'),('eff_pct','#2ca02c'),('eta_is','#ff7f0e')]:
        if col in df.columns: fig.add_trace(go.Scatter(x=df['ts'],y=df[col],name=col,mode='lines+markers',line=dict(color=color,width=2)))
    fig.update_layout(height=330,paper_bgcolor='white',plot_bgcolor='#f8fafc',margin=dict(l=30,r=30,t=40,b=30),title='Histórico')
    st.plotly_chart(fig,use_container_width=True)
    st.dataframe(df,use_container_width=True)

with st.sidebar:
    st.markdown('## Configuración')
    st.session_state['fuente']=st.radio('Fuente de datos',['Manual','ThingsBoard API','Loxone Miniserver'],index=['Manual','ThingsBoard API','Loxone Miniserver'].index(st.session_state['fuente']))
    st.session_state['metodo']=st.radio('Método de análisis',['Método 1 - Agua/Aire','Método 2 - Ciclo refrigerante'],index=['Método 1 - Agua/Aire','Método 2 - Ciclo refrigerante'].index(st.session_state['metodo']))
    st.session_state['size']=st.selectbox('Tamaño referencia',list(PRESETS.keys()),index=list(PRESETS.keys()).index(st.session_state['size']))
    if st.session_state['metodo']=='Método 2 - Ciclo refrigerante':
        st.session_state['ref']=st.selectbox('Refrigerante',list(REF_TABLES.keys()),index=list(REF_TABLES.keys()).index(st.session_state['ref']))
    st.markdown('---')

for k,v in PRESETS[st.session_state['size']].items(): st.session_state.setdefault(k,v)

vals={}
if st.session_state['fuente']=='Loxone Miniserver':
    try:
        with open('miniserver_data.json') as f: vals=json.load(f)
    except: vals={}
elif st.session_state['fuente']=='ThingsBoard API':
    st.markdown('### ThingsBoard API')
    tb_host=st.text_input('Host',value='https://thingsboard.cloud')
    tb_user=st.text_input('Usuario')
    tb_pass=st.text_input('Password',type='password')
    tb_dev=st.text_input('Device ID')
    if st.button('Cargar datos ThingsBoard'):
        try:
            token=requests.post(tb_host+'/api/auth/login',json={'username':tb_user,'password':tb_pass},timeout=10).json()['token']
            headers={'X-Authorization':'Bearer '+token}
            keys=['T_in_evap','T_out_evap','T_in_cond','T_out_cond','flow_evap','flow_cond','power_kw','p_suction','T_suction','p_discharge','T_discharge','p_cond_out']
            r=requests.get(tb_host+f'/api/plugins/telemetry/DEVICE/{tb_dev}/values/timeseries?keys='+','.join(keys),headers=headers,timeout=15)
            vals={k:float(v[0]['value']) for k,v in r.json().items() if v}
            st.success('Datos cargados')
        except Exception as e:
            st.error(str(e))

def g(name, default):
    try:
        return float(vals[name]) if name in vals and vals[name] not in [None,''] else float(default)
    except:
        return float(default)

tabs=st.tabs(['Diagnóstico','Histórico'])
with tabs[0]:
    if st.session_state['metodo']=='Método 1 - Agua/Aire':
        has_flow=st.checkbox('Tengo caudalímetros',value=True)
        c1,c2=st.columns(2)
        with c1:
            tie=st.number_input('T entrada evap (C)',value=g('T_in_evap',st.session_state['tie']),step=0.1)
            toe=st.number_input('T salida evap (C)',value=g('T_out_evap',st.session_state['toe']),step=0.1)
            tic=st.number_input('T entrada cond (C)',value=g('T_in_cond',st.session_state['tic']),step=0.1)
            toc=st.number_input('T salida cond (C)',value=g('T_out_cond',st.session_state['toc']),step=0.1)
        with c2:
            qe=st.number_input('Caudal evap (m3/h)',min_value=0.0,value=g('flow_evap',18.0),step=0.1) if has_flow else 0.0
            qc=st.number_input('Caudal cond (m3/h)',min_value=0.0,value=g('flow_cond',20.0),step=0.1) if has_flow else 0.0
            pel=st.number_input('Potencia compresor (kW)',min_value=0.1,value=g('power_kw',st.session_state['pel']),step=0.5)
            aux=st.number_input('Potencia auxiliares (kW)',min_value=0.0,value=float(st.session_state['aux']),step=0.5)
            p_s=st.number_input('p succión (bar) opcional',min_value=0.0,value=g('p_suction',st.session_state['p1']),step=0.1)
            t_s=st.number_input('T succión (C) opcional',value=g('T_suction',st.session_state['T1']),step=0.1)
            p_d=st.number_input('p descarga (bar) opcional',min_value=0.0,value=g('p_discharge',st.session_state['p2']),step=0.1)
            t_d=st.number_input('T descarga (C) opcional',value=g('T_discharge',st.session_state['T2']),step=0.1)
            p_co=st.number_input('p salida cond (bar) opcional',min_value=0.0,value=g('p_cond_out',st.session_state['p3']),step=0.1)
        if st.button('Analizar Método 1'):
            try:
                dt_e=float(tie)-float(toe); dt_c=float(toc)-float(tic)
                T_L=(float(tie)+float(toe))/2; T_H=(float(tic)+float(toc))/2
                T_LK=T_L+273.15; T_HK=T_H+273.15
                COP_CR=T_LK/(T_HK-T_LK) if T_HK>T_LK else 999
                ptot=float(pel)+float(aux)
                if has_flow:
                    Q_frio=q_kw(float(qe),dt_e); Q_calor=q_kw(float(qc),dt_c)
                    COP_R=Q_frio/ptot if ptot>0 else 0.0
                else:
                    Q_frio=0.0; Q_calor=0.0; COP_R=0.0
                eta_R=COP_R/COP_CR*100 if COP_CR>0 and has_flow else 0.0
                cols=st.columns(4)
                cols[0].metric('COP chiller', f'{COP_R:.2f}')
                cols[1].metric('η/Carnot', f'{eta_R:.1f}%')
                cols[2].metric('Q frío', f'{Q_frio:.1f} kW')
                cols[3].metric('Q calor', f'{Q_calor:.1f} kW')
                render_diags(diag_m1_basic(dt_e, dt_c, T_L, T_H, COP_R, 0.0, COP_CR, 0.0, has_flow)[0])
                render_diags(diag_m1_pressure(float(p_s) if p_s else None, float(p_d) if p_d else None, float(t_s) if t_s else None, float(t_d) if t_d else None, float(p_co) if p_co else None))
                save_history({'ts':datetime.now().isoformat(),'method':'M1','cop_real':round(COP_R,3),'eff_pct':round(eta_R,1),'eta_is':None,'dt_evap':round(dt_e,2),'dt_cond':round(dt_c,2)})
                if not has_flow: st.warning('Modo sin caudalímetros: COP absoluto no calculable.')
            except Exception as e:
                st.error(f'Error en Método 1: {e}')
    else:
        c1,c2=st.columns(2)
        with c1:
            p1=st.number_input('p1 succión (bar)',min_value=0.1,value=g('p_suction',st.session_state['p1']),step=0.1)
            T1=st.number_input('T1 succión (C)',value=g('T_suction',st.session_state['T1']),step=0.1)
            p2=st.number_input('p2 descarga (bar)',min_value=0.1,value=g('p_discharge',st.session_state['p2']),step=0.1)
            T2=st.number_input('T2 descarga (C)',value=g('T_discharge',st.session_state['T2']),step=0.1)
        with c2:
            p3=st.number_input('p3 condensación (bar)',min_value=0.1,value=g('p_cond_out',st.session_state['p3']),step=0.1)
            T3=st.number_input('T3 salida cond (C)',value=g('T_cond_out',st.session_state['T3']),step=0.1)
            eta_is=st.number_input('η isentrópica estimada',min_value=0.3,max_value=1.0,value=float(st.session_state['eta_is']),step=0.01)
        if st.button('Analizar Método 2'):
            try:
                h1,h2r,h3,h2s,T_evap_sat,T_cond_sat,src=get_enthalpies(st.session_state['ref'],float(p1),float(T1),float(p2),float(T2),float(p3),float(T3),float(eta_is))
                COP_R=(h2r-h3)/(h2r-h1) if (h2r-h1)>0 else 0.0
                T_LK=T_evap_sat+273.15; T_HK=T_cond_sat+273.15
                COP_Carnot=T_LK/(T_HK-T_LK) if T_HK>T_LK else 999
                eta_is_real=(h2s-h1)/(h2r-h1) if (h2r-h1)>0 else float(eta_is)
                diags,SH,SC,PR,eta_rel=diag_m2(T_evap_sat,T_cond_sat,float(T1),float(T2),float(T3),float(p1),float(p2),h1,h2r,h3,h2s,eta_is_real,COP_R,COP_Carnot)
                cols=st.columns(5)
                cols[0].metric('COP ciclo',f'{COP_R:.2f}')
                cols[1].metric('COP Carnot',f'{COP_Carnot:.2f}')
                cols[2].metric('η/Carnot',f'{eta_rel:.1f}%')
                cols[3].metric('η isent. real',f'{eta_is_real*100:.1f}%')
                cols[4].metric('PR',f'{PR:.2f}')
                st.caption('Fuente entalpías: '+src)
                render_diags(diags)
                save_history({'ts':datetime.now().isoformat(),'method':'M2','cop_real':round(COP_R,3),'eff_pct':round(eta_rel,1),'eta_is':round(eta_is_real,3),'SH':round(SH,2),'SC':round(SC,2),'PR':round(PR,2)})
            except Exception as e:
                st.error(f'Error en Método 2: {e}')

with tabs[1]:
    render_history('M1' if st.session_state['metodo']=='Método 1 - Agua/Aire' else 'M2')
