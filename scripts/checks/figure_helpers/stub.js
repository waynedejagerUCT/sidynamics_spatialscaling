// FIGURE HELPER (not pipeline code): data section or Node test harness for a plots/*.html figure, kept for reference.
const el = () => new Proxy(function(){}, { get: (t,k) => k==='getBoundingClientRect' ? ()=>({left:0,width:940}) : k==='querySelectorAll'? ()=>[] : el(), set: () => true, apply: () => el() });
global.document = { getElementById: () => el(), querySelectorAll: () => [], createElementNS: () => el(), documentElement: el() };
global.mk = () => el(); global.txt = () => el(); global.sci = v => String(v); global.tipShow=()=>{}; global.tipHide=()=>{};
