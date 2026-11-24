import {useEffect, useState} from 'react';

type Result<T> = {status: 'ready'; data: T} | {status: 'error'; error: string};
type Resource<T> = Result<T> | {status: 'loading' | 'idle'};

export function useResource<T>(url: string | null, fallback: string, version = 0): Resource<T> {
  const [response, setResponse] = useState<{url: string; version: number; result: Result<T>}>();
  useEffect(() => {
    if (!url) return;
    const endpoint = url;
    const controller = new AbortController();
    const publish = (result: Result<T>) => {
      if (!controller.signal.aborted) setResponse({url, version, result});
    };
    async function load() {
      try {
        const res = await fetch(endpoint, {signal: controller.signal});
        const body: unknown = await res.json();
        if (!res.ok) {
          const reason = body && typeof body === 'object' && 'error' in body ? body.error : null;
          throw new Error(typeof reason === 'string' ? reason : fallback);
        }
        publish({status: 'ready', data: body as T});
      } catch (error) {
        publish({status: 'error', error: error instanceof Error ? error.message : fallback});
      }
    }
    void load();
    return () => controller.abort();
  }, [url, version, fallback]);

  if (!url) return {status: 'idle'};
  if (response?.url !== url || response.version !== version) return {status: 'loading'};
  return response.result;
}
