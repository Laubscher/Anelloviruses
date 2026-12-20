'use strict';
function createReviewIgnores({genus, version, digest, auth}, options={}) {
  const api = 'https://api.github.com/repos/Laubscher/Anelloviruses/contents/';
  const path = '.github/requests/review-ignored/'+genus+'/'+version+'.json';
  const schema = 'scanellome-ignored-reviews-v1';
  const valid = acc => typeof acc === 'string' && /^[A-Za-z0-9][A-Za-z0-9_.-]{0,95}$/.test(acc);
  const where = options.location || globalThis.location;
  const hosted = where?.origin === 'https://laubscher.github.io' &&
    where.pathname === '/Anelloviruses/candidates/'+String(genus).toLowerCase()+'/review.html';
  const scope = hosted && /^[A-Z][a-z]+$/.test(genus) && /^20\d{2}\.[1-9]\d*(?:\.rc[1-9]\d*)?$/.test(version);
  const available = () => !!(scope && auth && /^[0-9a-f]{64}$/.test(digest));
  const requiresLogin = () => !auth?.account() || !auth.credential();
  const send = options.fetch || globalThis.fetch;
  async function call(name, token, body) {
    const headers = {Accept:'application/vnd.github+json','X-GitHub-Api-Version':'2026-03-10'};
    if (token) headers.Authorization = 'Bearer '+token;
    if (body) headers['Content-Type'] = 'application/json';
    const controller = new AbortController(), timer = setTimeout(()=>controller.abort(), 20000);
    try {
      const response = await send(api+name+(body?'':'?ref=dev'), {
        method:body?'PUT':'GET', headers, body:body ? JSON.stringify(body) : undefined,
        cache:'no-store', credentials:'omit', redirect:'error', referrerPolicy:'no-referrer', signal:controller.signal
      });
      if (!body && name===path && response.status===404) return null;
      if ([409,422].includes(response.status)) throw new Error('The ignored list changed. Reload Review before saving.');
      if (!response.ok) throw new Error('GitHub could not confirm the ignored list (HTTP '+response.status+'). Reload Review.');
      return await response.json();
    } catch (e) {
      if (e instanceof TypeError || e instanceof SyntaxError || e.name==='AbortError')
        throw new Error('Unable to verify the ignored list. Reload Review to check the latest status.');
      throw e;
    } finally {clearTimeout(timer)}
  }
  async function read(name,token) {
    const file = await call(name,token);
    if (file===null) return {ids:new Set()};
    if (file?.type!=='file' || !/^[a-f0-9]{40}$/.test(file.sha) || file.encoding!=='base64' ||
        typeof file.content!=='string' || file.content.length>1500000) throw new Error('Unsupported GitHub file.');
    const raw = Uint8Array.from(atob(file.content), c=>c.charCodeAt(0));
    const data = JSON.parse(new TextDecoder('utf-8',{fatal:true}).decode(raw));
    const sameVersion = data?.genus===genus && data.target_version===version;
    if (name!==path) {
      const hash = await (options.crypto || globalThis.crypto).subtle.digest('SHA-256',raw);
      return sameVersion && Array.from(new Uint8Array(hash),v=>v.toString(16).padStart(2,'0')).join('')===digest;
    }
    if (!sameVersion) throw new Error('Candidate version changed. Reload Review.');
    if (data.schema!==schema || !Array.isArray(data.ignored) || !data.ignored.every(valid) ||
        new Set(data.ignored).size!==data.ignored.length) throw new Error('Invalid ignored list. No changes saved.');
    return {ids:new Set(data.ignored),sha:file.sha};
  }
  async function saveMany(items,ignore=true){
    if (!available() || requiresLogin()) throw new Error('Connect to GitHub on the current candidate.');
    if (!Array.isArray(items) || !items.length || items.length>100 || !items.every(valid) ||
        new Set(items).size!==items.length || typeof ignore!=='boolean') throw new Error('Invalid accession or action.');
    const token = auth.credential();
    const {ids,sha} = await read(path,token);
    if (!await read('candidates/'+genus+'/state.json',token))
      throw new Error('Candidate changed. Curation actions are temporarily unavailable. Reload Review after the interface update.');
    if (items.every(acc=>ids.has(acc)===ignore)) return ids;
    if (!auth.account() || auth.credential()!==token) throw new Error('GitHub connection changed. Reconnect and try again.');
    for(const acc of items){
      if (ignore) ids.add(acc); else ids.delete(acc);
    }
    const title=items.length===1?items[0]:items.length+' accessions';
    const data = {schema,genus,target_version:version,ignored:[...ids].sort()};
    const result = await call(path,token,{
      message:(ignore?'Ignore ':'Restore ')+title+' in '+genus+' '+version+' review',
      branch:'dev',content:btoa(JSON.stringify(data,null,2)+'\n'),...(sha?{sha}:{})
    });
    if (!/^[a-f0-9]{40}$/.test(result?.commit?.sha) || result?.content?.path!==path)
      throw new Error('GitHub did not confirm this change. Reload Review.');
    return ids;
  }
  return {
    available,requiresLogin,
    async isCurrent() {
      if (!available()) return false;
      return read('candidates/'+genus+'/state.json',auth.credential()||'');
    },
    async load() {
      if (!scope) return new Set();
      return (await read(path,auth?.credential()||'')).ids;
    },
    save(acc,ignore) {
      if (typeof ignore!=='boolean') return Promise.reject(new Error('Invalid accession or action.'));
      return saveMany([acc],ignore);
    },
    ignoreMany(items) { return saveMany(items) }
  };
}
