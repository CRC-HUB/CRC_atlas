import type {Study} from './types';

export default function StudyAssayDetails({study}: {study: Study}) {
  const original = study.seq_type?.trim() ? study.seq_type : null;

  return <div className="study-assay-details">
    <p><b>Original assay</b> {original ? <code>{original}</code> : 'Not reported'}</p>
    {!!study.assays?.length && <ul aria-label="Standardized assays">
      {study.assays.map(assay => <li key={assay.original_seq_type ?? assay.assay_type}>
        <b>{assay.assay_type}</b> <span className="assay-detail-category">{assay.assay_category}</span>
        {!!assay.components.length && <span className="assay-detail-line">
          <b>Components</b> {assay.components.map(component => component.assay_type).join(', ')}
        </span>}
        {assay.mapping_status === 'partial' && <span className="assay-detail-line"><b>Classification needs review</b></span>}
        {assay.note && <span className="assay-detail-line">{assay.note}</span>}
      </li>)}
    </ul>}
  </div>;
}
