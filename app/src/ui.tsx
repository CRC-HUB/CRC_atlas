import {useLayoutEffect, useRef} from 'react';
import type {ReactNode} from 'react';
import {AlertCircle, LoaderCircle, Search} from 'lucide-react';
import type {LucideIcon} from 'lucide-react';

export function PageHeader({title, description, className = '', aside, eyebrow}: {
  title: string;
  description?: string;
  className?: string;
  aside?: ReactNode;
  eyebrow?: string;
}) {
  return (
    <header className={`heading page-heading ${className}`}>
      <div>
        {eyebrow && <div className="eyebrow">{eyebrow}</div>}
        <h1>{title}</h1>
        {description && <p>{description}</p>}
      </div>
      {aside}
    </header>
  );
}

export function MetricCard({label, value, note, icon: Icon, tone = 'teal'}: {
  label: string;
  value: number | string;
  note?: string;
  icon: LucideIcon;
  tone?: 'teal' | 'indigo' | 'amber';
}) {
  return (
    <article className="metric" data-tone={tone}>
      <div className="metric-top"><span>{label}</span><span className="metric-icon"><Icon size={18} aria-hidden="true"/></span></div>
      <strong>{value.toLocaleString()}</strong>
      {note && <small>{note}</small>}
    </article>
  );
}

export function Status({kind, title, children, id}: {
  kind: 'loading' | 'empty' | 'error';
  title: string;
  children?: ReactNode;
  id?: string;
}) {
  const Icon = kind === 'loading' ? LoaderCircle : kind === 'error' ? AlertCircle : Search;
  return <div className={`empty state-${kind}`} id={id} role={kind === 'error' ? 'alert' : 'status'}>
    <Icon className={kind === 'loading' ? 'spin' : undefined} size={22} aria-hidden="true"/>
    <b>{title}</b>
    {children && <div>{children}</div>}
  </div>;
}

export function Dialog({children, titleId, label, onClose, className = 'drawer'}: {
  children: ReactNode;
  titleId?: string;
  label?: string;
  onClose: () => void;
  className?: string;
}) {
  const dialog = useRef<HTMLDialogElement>(null);
  useLayoutEffect(() => {
    const element = dialog.current;
    if (!element) return;
    element.showModal();
    return () => element.close();
  }, []);
  return (
    <dialog
      ref={dialog}
      className={className}
      aria-label={label}
      aria-labelledby={titleId}
      onCancel={event => { event.preventDefault(); onClose(); }}
      onClick={event => {
        if (event.target !== event.currentTarget) return;
        const bounds = event.currentTarget.getBoundingClientRect();
        if (event.clientX < bounds.left || event.clientX > bounds.right ||
            event.clientY < bounds.top || event.clientY > bounds.bottom) onClose();
      }}
    >{children}</dialog>
  );
}
