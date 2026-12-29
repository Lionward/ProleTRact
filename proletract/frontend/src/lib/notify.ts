/** In-page messages and questions, instead of the browser's alert(), confirm() and prompt(). */
export type NoticeKind = 'info' | 'success' | 'error';
export interface Notice { id: number; kind: NoticeKind; text: string }

export interface Question {
  title: string;
  message?: string;
  /** Text of the button that goes ahead */
  confirm: string;
  danger?: boolean;
  /** Ask for a text with this label */
  input?: { label: string; value: string };
  /** null = cancelled; the text, or '' for a yes/no question */
  answer: (value: string | null) => void;
}

interface State { notices: Notice[]; question: Question | null }

let state: State = { notices: [], question: null };
let nextId = 1;
const listeners = new Set<() => void>();
const set = (next: Partial<State>) => { state = { ...state, ...next }; listeners.forEach(l => l()); };

export const subscribe = (listener: () => void) => { listeners.add(listener); return () => { listeners.delete(listener); }; };
export const getState = () => state;

export const dismiss = (id: number) => set({ notices: state.notices.filter(n => n.id !== id) });

/** Errors of an earlier try are out of date once it worked. */
export const clearErrors = () => set({ notices: state.notices.filter(n => n.kind !== 'error') });

const show = (kind: NoticeKind, text: string) => {
  const id = nextId++;
  // the same message twice is one message; keep the last few
  set({ notices: [...state.notices.filter(n => n.text !== text), { id, kind, text }].slice(-4) });
  // an error stays until it is closed: it may be needed to fix a path
  if (kind !== 'error') window.setTimeout(() => dismiss(id), 5000);
};

export const notify = {
  info: (text: string) => show('info', text),
  success: (text: string) => show('success', text),
  error: (text: string) => show('error', text),
};

/** Message of a failed request: the server's explanation if there is one. */
export const errorText = (error: any): string => {
  const detail = error?.response?.data?.detail;
  if (typeof detail === 'string') return detail.replace(/^\d{3}: /, '');
  if (error?.code === 'ERR_NETWORK') return 'The ProleTRact server does not answer. Is it still running?';
  return error?.message || 'Something went wrong';
};

const ask = (q: Omit<Question, 'answer'>) => new Promise<string | null>(resolve => {
  state.question?.answer(null);
  set({ question: { ...q, answer: value => { set({ question: null }); resolve(value); } } });
});

export const askConfirm = async (q: { title: string; message?: string; confirm: string; danger?: boolean }): Promise<boolean> =>
  (await ask(q)) !== null;

export const askText = (q: { title: string; label: string; value?: string; confirm: string }): Promise<string | null> =>
  ask({ title: q.title, confirm: q.confirm, input: { label: q.label, value: q.value || '' } });
